"""Analyze the seven-pad row for tagged actives and both matched readout fields."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import curve_fit

from ..tools.am241_pads import transport, W


def named_charge(counts, channels):
    """Kernel zero is outside; names match slots 1 through 98 (inclusive)."""
    if len(channels)!=98 or len(set(channels))!=98 or counts.ndim!=3 or counts.shape[-1]!=99:
        raise ValueError('Expected outside slot followed by 98 uniquely named pads')
    if (counts<0).any():
        raise ValueError('Negative raw charge')
    return counts[:,:,1:].sum(axis=1), counts[:,:,0].sum(axis=1)


def classify(q, noise, enc, signal, veto, multiplier, mode='measured'):
    amplitude = q + (0 if mode=='threshold' else enc*noise)
    if mode=='noise':
        hits = q > 0
    else:
        hits = (q if mode in ('truth','threshold') else amplitude) > multiplier*enc
    m = hits[:,signal].sum(1)
    rejected = hits[:,veto].any(1)
    energy = (amplitude[:,signal]*hits[:,signal]).sum(1)*W/1000
    return m, rejected, energy


def trajectories(events, steps, phi, row):
    x0 = steps[['x0_mm','y0_mm']].to_numpy()
    x1 = steps[['x1_mm','y1_mm']].to_numpy()
    d = x1-x0
    u = np.array([np.cos(phi),np.sin(phi)])
    pv = []
    for cell in row:
        poly = np.array(cell['vertices_mm'])
        edges = np.roll(poly,-1,axis=0)-poly
        rel = x0[:,None,:]-poly
        a = edges[:,0]*rel[:,:,1]-edges[:,1]*rel[:,:,0]
        b = edges[:,0]*d[:,1,None]-edges[:,1]*d[:,0,None]
        with np.errstate(divide='ignore',invalid='ignore'):
            t = -a/b
        lo = np.maximum(0,np.max(np.where(b>1e-12,t,-np.inf),axis=1))
        hi = np.minimum(1,np.min(np.where(b< -1e-12,t,np.inf),axis=1))
        pv.append(np.where((hi>lo+1e-9)&~np.any((abs(b)<=1e-12)&(a< -1e-8),axis=1),
                           (hi-lo)*np.linalg.norm(d,axis=1),0.))
    lengths = pd.DataFrame(np.array(pv).T,index=steps.event_id).groupby(level=0).sum().reindex(events.index,fill_value=0.)
    for k in ('stopped','exited'):
        if not steps[k].isin([0,1]).all():
            raise ValueError(f'Invalid path flag {k}')
    last = steps.groupby('event_id',sort=False).tail(1).set_index('event_id')
    ever_exit = steps.groupby('event_id').exited.any().reindex(events.index,fill_value=False)
    end = last[['x1_mm','y1_mm']].reindex(events.index).to_numpy()
    dr = end-events[['x_mm','y_mm']].to_numpy()
    angle = np.rad2deg(np.arctan2(u[0]*dr[:,1]-u[1]*dr[:,0],dr@u))
    stopped = last.stopped.reindex(events.index,fill_value=0).eq(1)
    angle[~stopped | (np.linalg.norm(dr,axis=1)<1e-6)] = np.nan
    total = pd.Series(np.linalg.norm(d,axis=1),index=steps.event_id).groupby(level=0).sum().reindex(events.index,fill_value=0.)
    on_row = lengths.sum(axis=1)
    if (on_row>total+1e-6).any():
        raise ValueError('Overlapping pad paths')
    return pd.DataFrame(dict(stopped=stopped, exited=ever_exit, angle_deg=angle,
                             row_pads_crossed=(lengths>1e-6).sum(axis=1),
                             along_row=stopped & ~ever_exit & (lengths.iloc[:,0]>0) &
                             (lengths.iloc[:,1]>0) & ((dr@u)>0) & (total-on_row<1e-5),
                             off_row_mm=(total-on_row).clip(lower=0)),index=events.index)


def gaussian(x,a,mu,sigma,bg):
    return a*np.exp(-.5*((x-mu)/sigma)**2)+bg


def fit_peak(energy):
    # The highest feature of an unwindowed charge-loss spectrum need not be alpha.
    energy = energy[(energy>=4500)&(energy<5650)]
    if len(energy)<100:
        return None
    edges = np.arange(0,5652,2.)
    y, _ = np.histogram(energy,edges)
    x = edges[:-1]+1
    s = gaussian_filter1d(y.astype(float),2)
    i = np.argmax(s)
    left = np.flatnonzero(s[:i]<s[i]/2)
    right = np.flatnonzero(s[i+1:]<s[i]/2)
    if not len(left) or not len(right) or x[left[-1]]<=4500 or x[i+right[0]+1]>=5648:
        return None
    hw = max(8.,(x[i+1+right[0]]-x[left[-1]])*.5)
    keep = abs(x-x[i])<=1.7*hw
    if y[keep].sum()<60:
        return None
    a,b = x[keep][[0,-1]]
    if a<=4500 or b>=5650:
        return None
    try:
        popt,_ = curve_fit(gaussian,x[keep],y[keep],p0=(s[i],x[i],hw/1.177,0.1),
                           bounds=([0,a,.5,0],[np.inf,b,2*hw,np.inf]),
                           sigma=np.sqrt(np.maximum(y[keep],1)),absolute_sigma=True,maxfev=1000)
    except (RuntimeError,ValueError):
        return None
    expected = gaussian(x[keep],*popt)
    from scipy.special import xlogy
    deviance = 2*np.sum(xlogy(y[keep],y[keep]/np.maximum(expected,1e-12))-y[keep]+expected)
    il, ir = left[-1], i+right[0]+1
    half = s[i]/2
    xl = x[il] + 2*(half-s[il])/(s[il+1]-s[il])
    xr = x[ir-1] + 2*(half-s[ir-1])/(s[ir]-s[ir-1])
    fw = xr-xl
    return popt, (a,b), float(deviance/max(1,len(expected)-4)), float(fw/x[i]*100)


def analyze(job):
    case, data, table, layout, scan = job
    cfg = json.loads((case/'detector.json').read_text())
    p = round(1000*cfg['gas_pressure_bar'])
    work = case/'transport'
    out = case/'analysis'
    out.mkdir(exist_ok=False)
    raw_events = pd.read_csv(work/'events.csv').set_index('event_id')
    ev = raw_events[raw_events.entered.eq(1)]
    if len(ev)<1 or not ev.index.is_unique:
        raise ValueError(f'Empty or duplicate event catalog: {case}')
    paths = pd.read_csv(work/'alpha-path.csv')
    if set(paths.event_id)!=set(ev.index):
        raise ValueError('Path and entry IDs do not match')
    cells = {c['channel']:c for c in json.loads(layout.read_text())['cells']}
    traj = trajectories(ev, paths, np.deg2rad(scan['azimuth_deg']),[cells[k] for k in scan['signal']])
    traj.insert(0,'entry_keV',ev.entry_keV)
    traj['entry_phi_deg'] = (np.rad2deg(np.arctan2(ev.dir_y,ev.dir_x))-scan['azimuth_deg']+180)%360-180
    traj['entry_elevation_deg'] = np.rad2deg(np.arcsin(ev.dir_z.clip(-1,1)))
    traj.to_csv(out/'trajectories.csv.gz')
    fig, ax = plt.subplots(layout='constrained')
    ax.hist(traj.angle_deg.dropna(),bins=np.linspace(-180,180,121),histtype='step',color='#005f91')
    ax.axvline(0,color='.5',lw=.8)
    ax.set(xlabel='Entry-to-stop XY angle relative to bore axis (deg)', ylabel='Events',
           title=f'{case.name} | stopped {traj.stopped.sum()}/{len(ev)}')
    fig.savefig(out/'azimuth.pdf')
    plt.close(fig)
    transport(work,data,pressure_mbar=p,fields=tuple(scan['field_V_cm']),transport_table=table,
              layout_file=layout,entries_only=True)
    metrics=[]
    for field in scan['field_V_cm']:
        with np.load(work/f'pads-{field}.npz') as v:
            channels = v['channel'].tolist()
            signal = [channels.index(k) for k in scan['signal']]
            veto = [channels.index(k) for k in scan['veto']]
            charge = np.zeros((len(ev),98),dtype=np.int32)
            outside = np.zeros(len(ev),dtype=np.int32)
            indices = ev.index.get_indexer(v['event_id'])
            if (indices<0).any() or len(np.unique(indices))!=len(indices):
                raise ValueError('Unmatched or duplicate pad IDs')
            charge[indices], outside[indices] = named_charge(v['counts'],channels)
        noise = np.random.default_rng(int(case.name.encode().hex(),16)).standard_normal(charge.shape)
        boot_rng = np.random.default_rng(124125)
        samples = boot_rng.integers(len(ev),size=(79,len(ev)))
        event_out = pd.DataFrame(charge[:,signal],columns=scan['signal'],index=ev.index)
        event_out['outside_array_e'] = outside
        event_out['total_98_e'] = charge.sum(1)
        for enc in scan['enc_e']:
            for mode in ('measured','truth','threshold','noise'):
                m, rejected, energy = classify(charge,noise,enc,signal,veto,scan['threshold_enc'],mode)
                accepted = (m>0)&~rejected
                if accepted.sum() != np.bincount(m[accepted],minlength=8)[1:].sum():
                    raise ValueError('Accepted multiplicities do not close')
                for level in range(8):
                    choose = accepted if level==0 else accepted&(m==level)
                    fit = fit_peak(energy[choose])
                    info=dict(case=case.name, elevation_deg=cfg['slit_tilt_deg'], field=field,enc=enc,mode=mode,multiplicity=level,
                              n_entered=len(ev),n_generated=len(raw_events),accepted=int(choose.sum()),
                              vetoed=int(rejected.sum()),m_zero=int((m==0).sum()),stopped=int(traj.stopped.sum()),
                              along_row=int(traj.along_row.sum()))
                    if fit:
                        (_, mu, sigma, _), _, dev, direct = fit
                        fwhm = 2*np.sqrt(2*np.log(2))*sigma
                        info.update(peak_keV=mu,sigma_keV=sigma,fwhm_keV=fwhm,R_pct=100*fwhm/mu,
                                    deviance_ndf=dev,direct_R_pct=direct)
                        if mode=='measured' and level==0:
                            widths=[]
                            for ix in samples:
                                result=fit_peak(energy[ix[choose[ix]]])
                                if result:
                                    _, rmu, rsigma, _ = result[0]
                                    widths.append(100*2*np.sqrt(2*np.log(2))*rsigma/rmu)
                            info['paired_bootstrap_valid']=len(widths)
                            if len(widths)>=60:
                                info['R_bootstrap_std_pct']=np.std(widths,ddof=1)
                    metrics.append(info)
                if mode=='measured':
                    event_out[f'M_{enc}']=m
                    event_out[f'veto_{enc}']=rejected
                    event_out[f'energy_keV_{enc}']=energy
                    event_out[f'signal_bits_{enc}'] = ((charge[:,signal]+enc*noise[:,signal] > scan['threshold_enc']*enc)
                                                      @ (1 << np.arange(len(signal))))
                    if enc==100:
                        plot_spectra(out,field,enc,energy,m,accepted,charge)
                        plot_scatter(out,field,enc,charge[:,signal],m,accepted,scan['signal'])
        event_out.to_csv(out/f'channels-{field}.csv.gz')
    pd.DataFrame(metrics).to_csv(out/'metrics.csv',index=False)
    print(case.name,len(ev),int(traj.stopped.sum()),int(traj.along_row.sum()),flush=True)


def plot_spectra(out,field,enc,energy,m,accepted,charge):
    fig, axes = plt.subplots(3,1,figsize=(9,9),layout='constrained')
    bins = np.arange(0,5701,25)
    axes[0].hist([energy[m>0],energy[accepted],charge[:,:98].sum(axis=1)*W/1000],bins=bins,
                 label=['7 pads, no veto','7 pads, veto applied','98 pads, no electronics'],histtype='step')
    for k in range(1,8):
        v = energy[accepted&(m==k)]
        if len(v):
            axes[1].hist(v,bins=bins,weights=np.full(len(v),1/len(v)),label=f'M={k}: {len(v)}',histtype='step')
    for ax,y in zip(axes,('Events / 25 keV','Fraction / 25 keV')):
        ax.set(xlabel='Energy (keV)',ylabel=y)
        if ax.get_legend_handles_labels()[0]:
            ax.legend(frameon=False,fontsize=8)
    fitted = fit_peak(energy[accepted])
    ax = axes[2]
    if fitted:
        pars, (lo,hi), dev, direct = fitted
        _,mu,sigma,_ = pars
        fwhm = 2*np.sqrt(2*np.log(2))*sigma
        ax.hist(energy[accepted],bins=np.arange(0,5652,2.),histtype='step')
        xx = np.linspace(lo,hi,250)
        ax.plot(xx,gaussian(xx,*pars),color='#a42946')
        ax.set(xlim=(lo,hi),xlabel='Energy (keV)',ylabel='Events / 2 keV',
               title=f'Local high-energy peak candidate: σ={sigma:.2f} keV · FWHM={fwhm:.2f} keV · FWHM/μ={100*fwhm/mu:.2f}% · deviance/ndf={dev:.2f}')
    else:
        ax.axis('off')
        ax.text(.5,.5,'No supported local peak fit',ha='center',transform=ax.transAxes)
    fig.suptitle(f'{field} V/cm · {enc} electrons RMS')
    fig.savefig(out/f'spectra-{field}.pdf')
    plt.close(fig)


def plot_scatter(out,field,enc,q,m,selected,channels):
    fig,axs=plt.subplots(1,len(channels),figsize=(15,3.9),sharey=True,layout='constrained')
    for i,(ax,k) in enumerate(zip(axs,channels)):
        groups = np.unique(m[selected]); labels=[]
        for g in groups:
            values = q[selected&(m==g),i]*W/1000
            jitter = np.random.default_rng(7+int(g)).uniform(-.22,.22,len(values))
            ax.scatter(g+jitter,values,s=6,alpha=.5)
            lo,med,hi=np.percentile(values,[16,50,84])
            ax.errorbar(g,med,[[med-lo],[hi-med]],fmt='_',capsize=3,color='k')
            labels.append(f'{g}\n{len(values)}')
        ax.set(xticks=groups,xticklabels=labels,title=k.removeprefix('ADC').replace('-IN','-'))
    axs[0].set_ylabel('Collected charge equivalent (keV)')
    fig.supxlabel('Signal multiplicity / events per group')
    fig.suptitle(f'Veto-passing events · {field} V/cm · {enc} electrons RMS')
    fig.savefig(out/f'channels-{field}.pdf')
    plt.close(fig)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('scan_dir','data','table'):
        p.add_argument(k,type=Path)
    p.add_argument('--workers',type=int,default=4)
    a=p.parse_args()
    scan=json.loads((a.scan_dir/'scan.json').read_text())
    layout=a.data/'alpha-phase2-20261123-flush/phase2-layout.json'
    jobs=[(f.parent,a.data,a.table,layout,scan) for f in sorted(a.scan_dir.glob('*/transport.complete'))]
    if not jobs:
        p.error('no completed transport cases')
    with ProcessPoolExecutor(a.workers) as pool:
        list(pool.map(analyze,jobs))
    summary = pd.concat([pd.read_csv(j[0]/'analysis/metrics.csv') for j in jobs],ignore_index=True)
    summary.to_csv(a.scan_dir/'metrics.csv',index=False)


if __name__=='__main__':
    main()
