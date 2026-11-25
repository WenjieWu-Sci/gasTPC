"""Two-fold validation of ENC-folded pad-charge templates for the red-frame scan."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pandas as pd
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import least_squares, minimize
from scipy.special import xlogy

from .am241_pads import FIELDS, W
from .fit_red25_enc import VIEWS, fit_window
from .fit_red25_spectra import BRANCH, FAMILY, FULL, LINE_KEV, MONO
from .red25_enc_study import BANDWIDTH, ENC, GRID, METRICS, TRUTH, peak_metrics, samples

# Covers inverse-mapped fit edges at the allowed shifts and width scales.
X = np.arange(4850.,5880.01,.5)
CENTRAL = (X >= GRID[0]) & (X <= GRID[-1])
LINES = np.rint(LINE_KEV).astype(int)
MODES = ("threshold only","threshold+noise")
SEED = 241126


def branch_weights(weights,branch):
    # Fix the relative strengths of the three primary lines in the template.
    # Preserve the observed total fraction and shapes of all other transitions.
    major = np.isin(branch, LINES)
    weighted = weights.copy()
    total = weights[:,major].sum(axis=1)
    for line, fraction in zip(LINES, BRANCH/BRANCH.sum()):
        ix = branch == line
        weighted[:,ix] *= (fraction*total / weights[:,ix].sum(axis=1))[:,None]
    return weighted


def response_parts(energy, sigma, weights, branch):
    """Per-branch templates; each replica contains its own training event counts."""
    labels = np.full(len(energy),5486) if branch is None else branch.astype(int)
    lines = np.unique(labels)
    w = weights if branch is None else branch_weights(weights,labels)
    ref_center = np.median(energy[labels==5486])
    centers = ref_center + (lines-5486)
    parts, raw = [], []
    for line in lines:
        ix = labels==line
        z = (X[None,:]-energy[ix,None])/sigma[ix,None]
        kernel = (np.exp(-.5*z*z)/(np.sqrt(2*np.pi)*sigma[ix,None])).astype("f")
        part = w[:,ix] @ kernel
        parts.append(part)
        raw.append(weights[:,ix] @ kernel if branch is not None else part)
    return lines, centers, np.stack(parts,axis=1), np.stack(raw,axis=1)


def evaluate_lines(x, parts, centers, delta, stretch):
    curves = [np.interp(c+(x-c-delta)/stretch,X,d,left=0,right=0)/stretch
              for c,d in zip(centers,parts)]
    return np.sum(curves,axis=0)


def fitted_width(edges, observed, parts, centers, start=(0.,1.)):
    """Profile area in the fit window; fit scale and shift to binned shape."""
    cdf = cumulative_trapezoid(parts,X,axis=1,initial=0)
    base = edges[None,:]-centers[:,None]
    def evaluate(v):
        delta,stretch=v
        t=(base-delta)/stretch
        u=(centers[:,None]+t-X[0])/(X[1]-X[0])
        i=np.floor(u).astype(int)
        if i.min()<0 or i.max()>=len(X)-1:
            raise ValueError("template grid is too narrow for this fit")
        left=np.take_along_axis(cdf,i,axis=1)
        # Quadratic CDF interpolation integrates the piecewise-linear PDF exactly;
        # the first derivative is continuous when a shifted edge crosses a grid point.
        frac=u-i
        h0=np.take_along_axis(parts,i,axis=1)
        h1=np.take_along_axis(parts,i+1,axis=1)
        height=h0+frac*(h1-h0)
        mass=np.diff((left+.5*(X[1]-X[0])*frac*(h0+height)).sum(axis=0))
        valid=mass>1.e-9
        mass=np.maximum(mass,1.e-9)
        deriv=np.column_stack((np.diff(-height.sum(axis=0)/stretch),
                               np.diff(-(height*t).sum(axis=0)/stretch)))
        deriv[~valid]=0.
        norm=observed.sum()/mass.sum()
        mu=mass*norm
        jac=norm*(deriv-mass[:,None]*deriv.sum(axis=0)/mass.sum())
        dev=mu-observed+xlogy(observed,observed/mu)
        res=np.sign(mu-observed)*np.sqrt(2*np.maximum(dev,0))
        factor=np.divide(1.-observed/mu,res,out=1./np.sqrt(mu),where=np.abs(res)>1.e-5)
        return res,jac*factor[:,None],norm,mu

    res=least_squares(lambda v:evaluate(v)[0],start,jac=lambda v:evaluate(v)[1],
                      bounds=([-20.,.55],[20.,1.65]),x_scale=[3.,.1],
                      ftol=2.e-7,xtol=1.e-7,max_nfev=160)
    if not res.success:
        def loss(v):
            residual=evaluate(v)[0]
            return residual @ residual
        res=minimize(loss,res.x,method="Nelder-Mead",bounds=[(-20.,20.),(.55,1.65)],
                     options={"maxiter":300,"xatol":1.e-6,"fatol":1.e-6})
    if not res.success or abs(res.x[0])>=19.999 or not .5501<res.x[1]<1.6499:
        raise RuntimeError(f"width fit failed or reached search limit: {res.message}, {res.x}")
    _,_,norm,counts=evaluate(res.x)
    delta,stretch=res.x
    fitted=norm*evaluate_lines(GRID,parts,centers,delta,stretch)
    return delta,stretch,norm,np.mean((counts-observed)**2)**.5,fitted


def bin_curve(curve, edges):
    cdf=cumulative_trapezoid(curve,X,initial=0.)
    return np.diff(np.interp(edges,X,cdf)).clip(min=0)


def one_case(folds, edges, enc, noise, key, nrep):
    response=[]
    for e,h,w,branch in folds:
        sigma=W/1000*enc*np.sqrt(h) if noise and enc else np.full(len(e),BANDWIDTH)
        response.append(response_parts(e,sigma,w,branch))
    fold_rows,values,injections=[],[],[]
    for j in (0,1):
        lines,centers,parts,_=response[j]
        target_lines,_,_,raw=response[1-j]
        trials=[]
        for i in range(nrep+1):
            target=raw[i].sum(axis=0)
            fit=fitted_width(edges,bin_curve(target,edges),parts[i],centers,
                             start=(0.,1.) if i==0 else nominal)
            delta,s,norm,rms,f=fit
            trials.append(np.r_[s,delta,norm,peak_metrics(f),peak_metrics(target[CENTRAL])])
            if i==0:
                nominal=(delta,s)
                template_n=len(folds[j][0])
                row=dict(**key,template_fold=j,template_events=template_n,target_events=len(folds[1-j][0]),
                         pivot_5486_keV=centers[lines==5486][0],A_events=norm*template_n,
                         bin_residual_rms=rms,template_prefit_FWHM_keV=peak_metrics(parts[0].sum(axis=0)[CENTRAL])[1])
                # A known deformation of the independent target tests both narrowing and broadening.
                # The baseline fit accounts for finite differences between the two MC samples.
                if key["mode"]=="threshold+noise" and enc==80 and key["component"] in (FULL,MONO):
                    pivots=row["pivot_5486_keV"]+target_lines-5486
                    for injected in (.8,1.,1.2):
                        changed=evaluate_lines(X,raw[0],pivots,0.,injected)
                        d,rec,_,_,pred=fitted_width(edges,bin_curve(changed,edges),parts[0],centers,nominal)
                        injections.append(dict(**key,template_fold=j,injected_scale=injected,
                                  recovered_scale=rec,recovered_over_nominal=rec/s,delta_keV=d,
                                  fitted_FWHM_keV=peak_metrics(pred)[1],injected_FWHM_keV=peak_metrics(changed[CENTRAL])[1]))
        result=np.array(trials)
        cols=("width_scale","delta_keV","relative_norm","fit_mode_keV","fit_FWHM_keV","fit_R_pct",
              "target_mode_keV","target_FWHM_keV","target_R_pct")
        for col,v in zip(cols,result.T):
            row[col]=v[0]
            row[col+"_stat"]=v[1:].std(ddof=1)
        row["fit_minus_target_R_pct_stat"]=(result[:,5]-result[:,8])[1:].std(ddof=1)
        fold_rows.append(row)
        values.append(result)
    # Primary report: fit independent target B with template A, and report the swap separately.
    # Do not add the two spectra together to assess quality or extract a new width.
    primary=fold_rows[0]
    row=dict(**key,n_events=sum(len(f[0]) for f in folds),target_events=primary["target_events"],
             bootstrap_replicas=nrep,kernel_estimator_keV=0. if noise and enc else BANDWIDTH,
             fit_min_keV=edges[0],fit_max_keV=edges[-1],primary_template_fold="A")
    for name,arr in (("fit",values[0][:,3:6]),("direct",values[0][:,6:9]),
                     ("fit_minus_direct",values[0][:,3:6]-values[0][:,6:9])):
        for k,metric in enumerate(METRICS):
            row[f"{name}_{metric}"]=arr[0,k]
            row[f"{name}_{metric}_stat"]=arr[1:,k].std(ddof=1)
    for name in ("width_scale","width_scale_stat","delta_keV","delta_keV_stat","relative_norm","A_events"):
        row[name]=primary[name]
    return row,fold_rows,injections


def analyze(args):
    root,old,source,field,nrep = args
    views,branch = samples(root,old,source,field)
    halves = np.array_split(np.random.default_rng(SEED).permutation(len(branch)),2)
    assert not np.intersect1d(*halves).size
    rng = np.random.default_rng(SEED+1)
    def fold_weights(ix):
        n=len(ix)
        return np.vstack([np.ones(n),rng.multinomial(n,np.full(n,1/n),size=nrep)]).astype("f")
    resampling = {k:[fold_weights(ix) for ix in halves] for k in ("mono","tagged")}
    rows,checks,injections = [],[],[]
    for view,charges,sel in views:
        mixed=view in (FULL,FAMILY)
        for enc in ENC:
            hit=charges>5*enc
            e=(charges*hit).sum(axis=1)*W/1000
            n=hit.sum(axis=1)
            assert np.all(n[sel]>0)
            folds=[]
            for ix,w in zip(halves,resampling["mono" if view==MONO else "tagged"]):
                selected=sel[ix]
                ids=ix[selected]
                folds.append((e[ids],n[ids],np.ascontiguousarray(w[:,selected]),branch[ids] if mixed else None))
            lo,hi=fit_window(source,mixed,enc)
            edges=np.arange(lo,hi+1,2.)
            for noise, mode in enumerate(MODES):
                key=dict(source=source,field_V_cm=field,component=view,ENC_e=enc,mode=mode)
                if enc==0 and noise:
                    row=dict(row,mode=mode)
                    fs=[dict(r,mode=mode) for r in fs]
                    inj=[]
                else:
                    row,fs,inj=one_case(folds,edges,enc,noise,key,nrep)
                rows.append(row);checks.extend(fs);injections.extend(inj)
    return pd.DataFrame(rows),pd.DataFrame(checks),pd.DataFrame(injections)


# Plot the shoulders of every populated alpha line, including those outside the fit window.
DISPLAY_ENERGY = np.arange(4300.,5600.01,.5)
LINE_ORDER = (5486,5443,5388,5544,5511,5470,5416,5322,5244,5225)
LINE_COLORS = ("#8251a0","#39a177","#c48224","#c4497e","#527dad","#9a6844",
               "#738e33","#596671","#a79b32","#8c4eff")
FAMILY_NAMES = ("α", "nuclear γ", "other prompt", "recoil")


def split_curves(energy, widths, labels, origins, event_weights):
    by_line = {line:np.zeros_like(DISPLAY_ENERGY) for line in np.unique(labels)}
    by_origin = {}
    direct = np.zeros_like(DISPLAY_ENERGY)
    for start in range(0,len(energy),256):
        sl = slice(start,start+256)
        sig = widths[sl,None]
        z = (DISPLAY_ENERGY[None,:]-energy[sl,None])/sig
        kernels = np.exp(-.5*z*z)/(np.sqrt(2*np.pi)*sig)
        direct += kernels.sum(axis=0)
        kernels *= event_weights[sl,None]
        for line in np.unique(labels[sl]):
            mask=labels[sl]==line
            by_line[line] += kernels[mask].sum(axis=0)
            for kind in np.unique(origins[sl][mask]):
                key=(line,kind)
                if key not in by_origin:
                    by_origin[key]=np.zeros_like(DISPLAY_ENERGY)
                by_origin[key] += kernels[mask & (origins[sl]==kind)].sum(axis=0)
    np.testing.assert_allclose(sum(by_line.values()),sum(by_origin.values()),atol=1e-10)
    return direct,by_line,by_origin


def component_page(pdf,view,source,field,mode,train,cases,lines):
    has_accompanying=view in (FULL,TRUTH)
    ncol=4 if has_accompanying else 3
    fig,axes=plt.subplots(5,ncol,figsize=(4*ncol,10.8),sharex="col",
                          gridspec_kw=dict(width_ratios=[1.15,1.1,.72]+([1.] if has_accompanying else [])))
    fig.subplots_adjust(left=.068 if has_accompanying else .081,right=.986,bottom=.095,top=.825,hspace=.42,wspace=.34)
    fig.suptitle(f"{view}    ·    {source}    ·    {field} V/cm    ·    {mode}",y=.989,fontsize=17)
    first = cases[0][-1]
    fig.text(.5,.947,f"Ne/CO₂ 90:10, 800 mbar   |   template fold {'AB'[train]} ({int(first.template_events):,} MC events)"
             f"   →   validation fold {'BA'[train]} ({int(first.target_events):,} separate MC events)",
             ha="center",fontsize=11)
    headers = ["Peak region","All α branches · log scale","Fit − validation MC"]
    if has_accompanying: headers.append("By charge origin · log scale")
    for ax,title in zip(axes[0],headers): ax.set_title(title,fontsize=11)
    colors = {line:LINE_COLORS[i%len(LINE_COLORS)] for i,line in enumerate(lines)}
    legend_handles={}
    origin_handles={}
    for row,(enc,obs,pieces,origin,r) in enumerate(cases):
        ax,logax,res=axes[row,:3]
        total=sum(pieces.values())
        for a in (ax,logax):
            for line,curve in pieces.items():
                # For a single-line sample this component coincides with the total.
                values = np.where(curve>=1e-8,curve,np.nan) if a==logax else curve
                label=f"{line} keV"
                h,=a.plot(DISPLAY_ENERGY,values,color=colors[line],lw=1.2)
                legend_handles[label]=h
        h,=ax.plot(DISPLAY_ENERGY,obs,color="#214d7e",lw=1.8,label="Validation MC")
        legend_handles["Validation MC"]=h
        h,=ax.plot(DISPLAY_ENERGY,total,color="#cb412b",ls="--",lw=1.6,label="Template sum")
        legend_handles["Template sum"]=h
        ax.set_ylim(bottom=0);ax.set_ylabel(f"ENC {enc} e⁻\nDensity (1/keV)",fontsize=9)
        ax.text(.02,.96,f"Peak {r.fit_mode_keV:.1f} keV\nFWHM {r.fit_FWHM_keV:.1f} keV\n"
                f"R: fit {r.fit_R_pct:.3f}%\nMC {r.target_R_pct:.3f}%\ns {r.width_scale:.3f} ± {r.width_scale_stat:.3f}",
                transform=ax.transAxes,va="top",fontsize=8)
        lo,hi=fit_window(source,view in (FULL,FAMILY),enc)
        in_window=(DISPLAY_ENERGY>=lo)&(DISPLAY_ENERGY<=hi)
        res.axhline(0,color=".5",lw=.7)
        res.plot(DISPLAY_ENERGY[in_window],(total-obs)[in_window]*1e3,color="#444b56",lw=1.)
        logax.set(yscale="log",ylim=(1e-8,max(.04,1.25*total.max())))
        # Keep the source region in view even if a rare branch is absent in a fold.
        lower=4400 if 5416 in lines else (5000 if source=="assembly" else 5130)
        logax.set_xlim(lower,5585)
        if has_accompanying:
            oa=axes[row,3]
            for kind,curve in sorted(origin.items()):
                label=" + ".join(name for j,name in enumerate(FAMILY_NAMES) if kind & (1<<j))
                h,=oa.plot(DISPLAY_ENERGY,np.where(curve>=1e-8,curve,np.nan),
                           color={1:"#237974",3:"#a84360",5:"#ca7412",9:"#78529b"}.get(kind,plt.get_cmap("tab10")(int(kind)%10)),
                           lw=1.15)
                origin_handles[label]=h
            oa.set(yscale="log",ylim=(1e-8,max(.04,1.25*total.max())),xlim=(lower,5585))
        for a in axes[row]: a.grid(axis="y",alpha=.16)
    lo,hi=fit_window(source,view in (FULL,FAMILY),max(ENC))
    for j in (0,2): axes[-1,j].set_xlim(lo,hi)
    labels=["Validation MC","Template sum"]+[f"{l} keV" for l in lines if f"{l} keV" in legend_handles]
    fig.legend([legend_handles[l] for l in labels],labels,loc="upper center",bbox_to_anchor=(.5,.929),
               ncol=min(7,len(labels)),frameon=False,fontsize=9)
    if origin_handles:
        fig.legend(origin_handles.values(),origin_handles.keys(),loc="lower center",bbox_to_anchor=(.5,.012),
                   ncol=4,frameon=False,fontsize=8,title="Charge contributors on selected pads (exclusive event classes)",title_fontsize=8)
    fig.text(.5,.055,"Reconstructed energy (keV)     |     Residual in 10⁻³ / keV; shown within the fit window",ha="center",fontsize=10)
    pdf.savefig(fig);plt.close(fig)


def plot_fold_components(root,old,out,params):
    from .report_am241 import ordered_layout, read_sample
    layout=ordered_layout()
    audit=[]
    with PdfPages(out/"template-spectra.pdf") as pdf:
        for source in ("assembly","exit"):
            for field in FIELDS:
                views,branch=samples(root,old,source,field)
                families,_,_,ids=read_sample(root,"tagged",source,field,layout)
                families=families[np.argsort(ids)][:,:,layout.red_frame.to_numpy()]
                halves=np.array_split(np.random.default_rng(SEED).permutation(len(branch)),2)
                for view,q,sel in sorted(views,key=lambda v: VIEWS.index(v[0])):
                    mixed=view in (FULL,FAMILY)
                    labels=branch.astype(int) if mixed else np.full(len(branch),5486)
                    lines=[l for l in LINE_ORDER if np.any(labels[sel]==l)]
                    lines+=sorted(set(labels[sel])-set(lines))
                    for mode in reversed(MODES):
                        pages=[[],[]]
                        for enc in ENC:
                            hit=q>5*enc
                            energy=(q*hit).sum(1)*W/1000
                            widths=enc*W/1000*np.sqrt(hit.sum(1)) if mode==MODES[1] and enc else np.full(len(q),BANDWIDTH)
                            origins=np.ones(len(q),dtype=int)
                            if view in (FULL,TRUTH):
                                active=(families*hit[:,None,:]).sum(axis=2)>0
                                origins=active @ (1<<np.arange(active.shape[1]))
                            groups=[]
                            for ix in halves:
                                ix=ix[sel[ix]]; tags=labels[ix]
                                weights=np.ones((1,len(ix)))
                                if mixed: weights=branch_weights(weights,tags)
                                groups.append(split_curves(energy[ix],widths[ix],tags,origins[ix],weights[0]))
                            for j in (0,1):
                                r=params.loc[(source,field,view,enc,mode,j)]
                                direct=groups[1-j][0]/r.target_events
                                def fitted(line,curve):
                                    pivot=r.pivot_5486_keV+line-5486
                                    u=pivot+(DISPLAY_ENERGY-pivot-r.delta_keV)/r.width_scale
                                    return r.relative_norm/(r.target_events*r.width_scale)*np.interp(
                                        u,DISPLAY_ENERGY,curve,left=0,right=0)
                                pieces={k:fitted(k,v) for k,v in groups[j][1].items()}
                                origin={}
                                for (line,kind),curve in groups[j][2].items():
                                    origin[kind]=origin.get(kind,0)+fitted(line,curve)
                                total=sum(pieces.values())
                                np.testing.assert_allclose(total,sum(origin.values()),atol=2e-12)
                                # Verify the displayed curves reproduce the stored fold-specific fit.
                                for curve,expected in ((total,[r.fit_mode_keV,r.fit_FWHM_keV]),
                                                       (direct,[r.target_mode_keV,r.target_FWHM_keV])):
                                    measured=peak_metrics(np.interp(GRID,DISPLAY_ENERGY,curve))[:2]
                                    np.testing.assert_allclose(measured,expected,atol=.007,rtol=0)
                                pages[j].append((enc,direct,pieces,origin,r))
                                ix=halves[j][sel[halves[j]]]
                                for line in lines:
                                    count=int(np.sum(labels[ix]==line))
                                    audit.append(dict(source=source,field_V_cm=field,component=view,ENC_e=enc,
                                         mode=mode,template_fold=j,birth_keV=line,template_events=count))
                        for j,page in enumerate(pages):
                            component_page(pdf,view,source,field,mode,j,page,lines)
    pd.DataFrame(audit).to_csv(out/"template-branch-counts.csv",index=False)


def render_resolution(out,rows,folds):
    with PdfPages(out/"template-resolution.pdf") as pdf:
        for view in VIEWS:
            for mode in reversed(MODES):
                fig,axes=plt.subplots(2,2,figsize=(10,7),layout="constrained")
                fig.suptitle(f"{view}   ·   {mode}   ·   Ne/CO₂ 90:10, 800 mbar\nFree-width fits using independent template and validation events")
                for i,source in enumerate(("assembly","exit")):
                    for j,field in enumerate(FIELDS):
                        ax=axes[i,j]
                        k=(source,field,view,mode)
                        sub=rows.xs(k,level=(0,1,2,4)).sort_index()
                        other=folds.xs((*k,1),level=(0,1,2,4,5)).sort_index()
                        ax.errorbar(other.index,other.fit_R_pct,yerr=other.fit_R_pct_stat,fmt="s:",
                                    ms=3,color="#8d5992",label="Swap: B template, A data",capsize=2)
                        ax.plot(sub.index,sub.direct_R_pct,"o-",color="#225a93",lw=2,label="Direct width of B")
                        ax.errorbar(sub.index,sub.fit_R_pct,yerr=sub.fit_R_pct_stat,ls="--",marker="o",
                                    mfc="none",ms=7,color="#cf6026",label="A template, B data (1 SD)",capsize=2)
                        ax.axhline(1,color=".55",lw=.7);ax.set_title(f"{source}  ·  {field} V/cm")
                        ax.grid(axis="y",alpha=.16)
                axes[0,0].legend(fontsize=8)
                fig.supxlabel("Single-channel ENC (e⁻ RMS)");fig.supylabel("Main-peak FWHM / peak (%)")
                pdf.savefig(fig);plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("root","old","out"): p.add_argument(arg,type=Path)
    p.add_argument("--replicas",type=int,default=199)
    a=p.parse_args()
    jobs=[(a.root,a.old,s,f,a.replicas) for s in ("assembly","exit") for f in FIELDS]
    with ProcessPoolExecutor(max_workers=4) as pool:
        parts=list(pool.map(analyze,jobs))
    keys=["source","field_V_cm","component","ENC_e","mode"]
    r=pd.concat([part[0] for part in parts]).set_index(keys).sort_index()
    folds=pd.concat([part[1] for part in parts]).set_index(keys+["template_fold"]).sort_index()
    injection=pd.concat([part[2] for part in parts],ignore_index=True)
    assert len(r)==160 and r.index.is_unique and len(folds)==320 and len(injection)==48
    a.out.mkdir(exist_ok=True,parents=True)
    r.to_csv(a.out/"template-results.csv")
    folds.to_csv(a.out/"template-parameters.csv")
    injection.to_csv(a.out/"width-injection.csv",index=False)
    render_resolution(a.out,r,folds)
    plot_fold_components(a.root,a.old,a.out,folds)
