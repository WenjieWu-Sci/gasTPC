"""Two-fold validation of ENC-folded pad-charge templates for the red-frame scan."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pandas as pd
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import minimize_scalar
from scipy.special import xlogy

from .am241_pads import FIELDS, W
from .fit_red25_enc import VIEWS, fit_window
from .fit_red25_spectra import BRANCH, FAMILY, FULL, LINE_KEV, MONO
from .red25_enc_study import BANDWIDTH, ENC, GRID, METRICS, peak_metrics, samples

# Covers the reference peak grid and the largest fit window plus a 15-keV shift.
X = np.arange(5120.,5580.01,.5)
CENTRAL = (X >= GRID[0]) & (X <= GRID[-1])
LINES = np.rint(LINE_KEV).astype(int)
MODES = ("threshold only","threshold+noise")
SEED = 241126


def fold_densities(energies, sigma, weights, branch):
    z = (X[None,:]-energies[:,None])/sigma[:,None]
    kernels = (np.exp(-.5*z*z)/(np.sqrt(2*np.pi)*sigma[:,None])).astype("f")
    direct = weights @ kernels
    if branch is None:
        return direct, direct
    # Fix the relative strengths of the three primary lines in the template.
    # Preserve the observed total fraction and shapes of all other transitions.
    major = np.isin(branch, LINES)
    weighted = weights.copy()
    total = weights[:,major].sum(axis=1)
    for line, fraction in zip(LINES, BRANCH/BRANCH.sum()):
        ix = branch == line
        weighted[:,ix] *= (fraction*total / weights[:,ix].sum(axis=1))[:,None]
    return direct, weighted @ kernels


def match_template(edges, target, template):
    # Integrate each event-averaged density before comparing the 2 keV bins.
    ct = cumulative_trapezoid(target, X, initial=0.)
    cm = cumulative_trapezoid(template, X, initial=0.)
    observed = np.diff(np.interp(edges,X,ct)).clip(min=0.)
    def expected(shift):
        return np.diff(np.interp(edges-shift,X,cm)).clip(min=1e-12)
    def loss(shift):
        y = expected(shift)
        return -np.sum(xlogy(observed,y/y.sum()))
    opt = minimize_scalar(loss,bounds=(-15.,15.),method="bounded")
    if not opt.success or abs(opt.x)>14.99:
        raise RuntimeError("Energy shift outside supported calibration range")
    mu = expected(opt.x)
    scale = observed.sum()/mu.sum()
    fitted = scale*np.interp(GRID-opt.x,X,template)
    return fitted, scale, opt.x, np.mean((mu*scale-observed)**2)**.5


def one_case(folds, edges, enc, noise, key, nrep):
    direct, templates = [], []
    for e,h,w,branch in folds:
        sigma = W/1000*enc*np.sqrt(h) if noise and enc else np.full(len(e),BANDWIDTH)
        d,t = fold_densities(e,sigma,w,branch)
        direct.append(d); templates.append(t)
    curves, fold_rows, values = [], [], []
    for i in range(nrep+1):
        predicted = np.zeros_like(GRID)
        observed = direct[0][i,CENTRAL]+direct[1][i,CENTRAL]
        for j in (0,1):
            target = direct[1-j][i]
            f,scale,shift,rms = match_template(edges,target,templates[j][i])
            predicted += f
            if i==0:
                vals = peak_metrics(f)
                ref = peak_metrics(target[CENTRAL])
                train_n = len(folds[j][0])
                fold_rows.append(dict(**key,template_fold=j,template_events=train_n,
                                    target_events=len(folds[1-j][0]),A_events=scale*train_n,
                                    relative_norm=scale,delta_keV=shift,bin_residual_rms=rms,
                                    fit_mode_keV=vals[0],target_mode_keV=ref[0],
                                    fit_FWHM_keV=vals[1],target_FWHM_keV=ref[1],
                                    fit_R_pct=vals[2],target_R_pct=ref[2]))
        # Sum both held-out predictions first, then measure the connected FWHM.
        values.append(np.r_[peak_metrics(predicted),peak_metrics(observed)])
        if i==0:
            curves = pd.DataFrame(dict(**key,energy_keV=GRID,direct=observed,template=predicted))
    values = np.array(values)
    row = dict(**key,n_events=sum(len(f[0]) for f in folds),bootstrap_replicas=nrep,
               kernel_estimator_keV=0. if noise and enc else BANDWIDTH,
               fit_min_keV=edges[0],fit_max_keV=edges[-1])
    for name,arr in (("fit",values[:,:3]),("direct",values[:,3:]),("fit_minus_direct",values[:,:3]-values[:,3:])):
        for k,metric in enumerate(METRICS):
            row[f"{name}_{metric}"]=arr[0,k]
            row[f"{name}_{metric}_stat"]=arr[1:,k].std(ddof=1)
    return row,fold_rows,curves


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
    rows,checks,curves = [],[],[]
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
                    cs=cs.assign(mode=mode)
                else:
                    row,fs,cs=one_case(folds,edges,enc,noise,key,nrep)
                rows.append(row);checks.extend(fs);curves.append(cs)
    return pd.DataFrame(rows),pd.DataFrame(checks),pd.concat(curves)


def render(out,rows,curves,gaussian):
    with PdfPages(out/"template-spectra.pdf") as pdf:
        for view in VIEWS:
            for source in ("assembly","exit"):
                for mode in reversed(MODES):
                    fig,axes=plt.subplots(5,2,figsize=(11,12),layout="constrained",sharex=True)
                    fig.suptitle(f"{view}  ·  {source}  ·  {mode}\nNe/CO₂ 90:10, 800 mbar   |   sums of held-out predictions",fontsize=14)
                    for i,enc in enumerate(ENC):
                        for j,field in enumerate(FIELDS):
                            ax=axes[i,j]; key=(source,field,view,enc,mode)
                            r,c=rows.loc[key],curves.loc[key]
                            c=c[c.energy_keV.between(r.fit_min_keV,r.fit_max_keV)]
                            ax.plot(c.energy_keV,c.direct/r.n_events,lw=2.5,color="#225a93",label="Direct spectrum")
                            ax.plot(c.energy_keV,c.template/r.n_events,lw=1.3,ls="--",color="#cf6026",label="Fitted template")
                            ax.text(.02,.95,f"ENC {enc} e⁻\nPeak {r.fit_peak_keV:.2f} keV\nFWHM {r.fit_FWHM_keV:.2f} keV\nR {r.fit_R_pct:.3f}%",ha="left",va="top",transform=ax.transAxes,fontsize=8)
                            ax.set_ylim(bottom=0);ax.grid(axis="y",alpha=.16)
                            if i==0: ax.set_title(f"{field} V/cm")
                    axes[0,1].legend(fontsize=8,loc="upper right")
                    fig.supxlabel("Reconstructed energy (keV)");fig.supylabel("Probability density (1/keV)")
                    pdf.savefig(fig);plt.close(fig)
    with PdfPages(out/"template-resolution.pdf") as pdf:
        for view in VIEWS:
            for mode in reversed(MODES):
                fig,axes=plt.subplots(2,2,figsize=(10,7),layout="constrained")
                fig.suptitle(f"{view}   ·   {mode}   ·   Ne/CO₂ 90:10, 800 mbar")
                for i,source in enumerate(("assembly","exit")):
                    for j,field in enumerate(FIELDS):
                        ax=axes[i,j]
                        k=(source,field,view,mode)
                        sub=rows.xs(k,level=(0,1,2,4)).sort_index()
                        old=gaussian.xs(k,level=(0,1,2,4)).sort_index()
                        ax.plot(old.index,old.fit_R_pct,"s:",color="#8d5992",label="Gaussian fit")
                        ax.plot(sub.index,sub.direct_R_pct,"o-",color="#225a93",lw=2,label="Direct width")
                        ax.errorbar(sub.index,sub.fit_R_pct,yerr=sub.fit_R_pct_stat,ls="--",marker="o",
                                    mfc="none",ms=7,color="#cf6026",label="Template fit (1 SD)",capsize=2)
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
    r,folds,c=[pd.concat(group).set_index(keys).sort_index() for group in zip(*parts)]
    assert len(r)==160 and r.index.is_unique and len(folds)==320
    g=pd.read_csv(a.root/"enc-peak-fits/enc-peak-fits.csv").set_index(keys).reindex(r.index)
    for metric in METRICS:
        np.testing.assert_allclose(r[f"direct_{metric}"],g[f"direct_{metric}"],rtol=0,atol=.00005 if metric=="R_pct" else .002)
        r[f"gaussian_{metric}"]=g[f"fit_{metric}"]
    a.out.mkdir(exist_ok=True,parents=True)
    r.to_csv(a.out/"template-results.csv")
    folds.to_csv(a.out/"template-parameters.csv")
    render(a.out,r,c,g)
