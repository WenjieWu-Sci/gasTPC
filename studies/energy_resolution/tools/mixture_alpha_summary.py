"""Peak and leakage response with pre-ADC independent Gaussian channel noise."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize_scalar
from scipy.special import ndtr, ndtri, log_ndtr
from scipy.stats import qmc

CAP = 40000.


def components(pads, enc, capped):
    """Integrate unsaturated normals analytically and near-rail channels by Sobol."""
    n, k = pads.shape
    if not capped or enc==0:
        base = np.minimum(pads,CAP).sum(1) if capped else pads.sum(1)
        noise = np.full(n, np.sqrt(k)*enc)
        return base,noise,base,noise,np.ones(n)
    t = (CAP-pads)/enc
    # Express clipped mean about min(q,CAP) for stable far-tail arithmetic.
    shift = ndtr(-abs(t))*abs(t) - np.exp(-.5*t*t)/np.sqrt(2*np.pi)
    mean = np.minimum(pads,CAP)+enc*shift
    first = t*ndtr(-t)-np.exp(-.5*t*t)/np.sqrt(2*np.pi)
    var = enc**2*np.maximum(0,ndtr(t)+t*t*ndtr(-t)-t*np.exp(-.5*t*t)/np.sqrt(2*np.pi)-first**2)
    near = abs(t)<8
    floor_sum = np.where(t>=8,pads,np.where(t<=-8,CAP,0)).sum(1)
    floor_sd = np.sqrt((t>=8).sum(1))*enc
    x,sd,weights = [],[],[]
    for count in np.unique(near.sum(1)):
        subset = near.sum(1)==count
        if count==0:
            x.append(floor_sum[subset]); sd.append(floor_sd[subset]); weights.append(np.ones(subset.sum()))
            continue
        z = ndtri(qmc.Sobol(int(count),scramble=True,seed=83151).random_base2(6))
        nearq = pads[subset][near[subset]].reshape(-1,count)
        draws = np.minimum(nearq[:,None,:]+enc*z,CAP).sum(2) + floor_sum[subset,None]
        x.append(draws.ravel()); sd.append(np.repeat(floor_sd[subset],len(z)))
        weights.append(np.full(draws.size,1/len(z)))
    return mean.sum(1), np.sqrt(var.sum(1)), np.concatenate(x),np.concatenate(sd),np.concatenate(weights)


def width(pads,scale,enc,capped):
    loc,noise,x,sd,weight = components(pads,enc,capped)
    loc,noise,x,sd = [a*scale for a in (loc,noise,x,sd)]
    n=len(loc)
    q25,q75=np.percentile(loc,[25,75])
    h=n**(-.2)*np.hypot(min(np.std(loc,ddof=1),(q75-q25)/1.349),np.sqrt(np.mean(noise**2)))
    # Sub-electron bandwidth resolves ADC charge quanta instead of a continuous peak.
    if h<=0 or (capped and enc==0 and h < scale/2):
        return {},None
    sigma=np.hypot(h,sd)
    weight=weight/(n*sigma*np.sqrt(2*np.pi))
    def density(t):
        return np.dot(weight,np.exp(-.5*((t-x)/sigma)**2))
    grid=np.linspace(x.min()-6*sigma.max(),x.max()+6*sigma.max(),2049)
    for attempt in range(2):
        den=np.array([density(v) for v in grid])
        idx=den.argmax()
        mode=minimize_scalar(lambda v:-density(v),bounds=(grid[idx-1],grid[idx+1]),method="bounded").x
        half=density(mode)/2
        edges=np.flatnonzero(np.diff(den>half))
        left=edges[grid[edges+1]<=mode]
        right=edges[grid[edges]>=mode]
        if len(left) and len(right) and den[idx]>half:
            lo,hi=[brentq(lambda v:density(v)-half,grid[i],grid[i+1]) for i in (left[-1],right[0])]
            if lo < mode < hi:
                break
        if attempt==1:
            return {},(grid,den)
        # An ADC pile-up can be much narrower than the full wall-loss tail.
        # Resolve both sides of the dominant cluster before interpolating half height.
        anchors=np.unique(np.r_[np.percentile(loc,[10,25,50,75,90]),grid[idx]])
        offsets=np.linspace(-8,8,129)*sigma.min()
        grid=np.unique(np.r_[grid,(anchors[:,None]+offsets).ravel()])
    return dict(mode_keV=mode,FWHM_keV=hi-lo,R_pct=100*(hi-lo)/mode,
                half_height_intervals=len(edges)//2,bandwidth_keV=h),(grid,den)


def summary(path):
    source=path.parent.name
    gas,bar,field=path.stem.split("-")
    p=float(bar[:-3]); v=float(field[:-3])
    rows=[]; curves={}
    with np.load(path) as f:
        q=f["pad_counts"]
        a=q[:,f["red25"]]
        n49=q.sum(1); n25=a.sum(1)
        valid=np.isfinite(f["entry_keV"]) & (f["primary"]>0) & (n49>0)
        meta=dict(gas=gas,bar=p,field_V_cm=v,source=source,F=float(f["F"]),W_eV=float(f["W_eV"]),
                  incident=1000,entered=int(np.isfinite(f["entry_keV"]).sum()),n49=int(valid.sum()),
                  invalid_entered=int(np.sum(np.isfinite(f["entry_keV"]) & (f["primary"]<0))))
        for cut in (-1,30,20,10,5,1):
            use=valid if cut<0 else valid & (100*(n49-n25)<=cut*n49)
            n=int(use.sum())
            for mode,pads in (("49",q),("25",a),("25cap",a)):
                for enc in (0,30,78):
                    sat=(a[use].max(1)>CAP) if enc==0 else -np.expm1(log_ndtr((CAP-a[use])/enc).sum(1))
                    row=dict(**meta,cut_pct=cut,readout=mode,ENC=enc,n=n,
                             eff_incident=n/1000,eff_49=n/meta["n49"],
                             sat25_probability=sat.mean() if n else np.nan,quality="LOW_N" if n<30 else "OK")
                    if n>=3:
                        result,curve=width(pads[use],meta["W_eV"]/1000,enc,mode=="25cap")
                        row.update(result)
                        if not result: row["quality"]="WIDTH_UNRESOLVED"
                        if cut==-1 and enc==30 and curve:
                            curves["energy_"+mode],curves["density_"+mode]=curve
                    rows.append(row)
    out=path.parents[2]/"spectra"/source
    out.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(out/path.name,**curves)
    return rows


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root",type=Path)
    opts=cli.parse_args()
    files=sorted((opts.root/"pads").glob("*/*.npz"))
    with ProcessPoolExecutor(10) as pool:
        rows=[r for rr in pool.map(summary,files) for r in rr]
    pd.DataFrame(rows).to_csv(opts.root/"response-summary.csv",index=False)

