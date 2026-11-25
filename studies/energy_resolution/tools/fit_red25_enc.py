"""Fit the red-frame ENC spectra and compare peak widths with paired event resampling."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pandas as pd
from scipy.optimize import brentq, least_squares, minimize_scalar
from scipy.special import ndtr, xlogy

from .am241_pads import FIELDS, W
from .fit_red25_spectra import BRANCH, LINE_KEV, NOMINAL_SPACING_SIGMA, FULL, FAMILY, MONO
from .red25_enc_study import BANDWIDTH, ENC, METRICS, SEED, TRUTH, density, peak_metrics, samples

VIEWS = (FULL, FAMILY, MONO, TRUTH)
SQRT_2PI = np.sqrt(2*np.pi)


def fit_window(source, triplet, enc):
    # Preserve the previous assembly triplet window at ENC=0. Extend both sides
    # to include the broadened flanks and threshold-induced low-energy shift.
    if source == "assembly":
        lo, hi = (5260, 5460) if triplet else (5330, 5460)
    else:
        lo, hi = (5358, 5510) if triplet else (5460, 5510)
    return lo - 2*round(.20*enc), hi + 2*round(.10*enc)


class PeakModel:
    def __init__(self, edges, triplet, start):
        self.edges = edges
        self.offsets = LINE_KEV-LINE_KEV[0] if triplet else np.zeros(1)
        self.ratios = BRANCH / BRANCH[0] if triplet else np.ones(1)
        self.triplet = triplet
        self.start = [8000., start, 13., .5] + ([0., 0.] if triplet else [])
        self.lower = [1., start-80, 1., 0.] + ([-20., -20.] if triplet else [])
        self.upper = [20000., start+40, 100., 200.] + ([20., 20.] if triplet else [])

    def centers(self, x):
        return x[1] + self.offsets + np.r_[0., x[4:]]

    def bins(self, x):
        z = (self.edges[:, None]-self.centers(x))/x[2]
        phi = np.exp(-.5*z*z)/SQRT_2PI
        prob = np.diff(ndtr(z), axis=0) @ self.ratios
        means = np.maximum(x[0]*prob + np.diff(self.edges)*x[3], 1e-12)
        dmu = -np.diff(phi, axis=0) * (x[0]/x[2]) * self.ratios
        dsigma = -np.diff(z*phi, axis=0) @ self.ratios * (x[0]/x[2])
        jac = np.column_stack((prob, dmu.sum(axis=1), dsigma, np.diff(self.edges), dmu[:,1:]))
        return means, jac

    def fit(self, observed, start):
        def evaluate(x):
            mu, jac = self.bins(x)
            terms = mu-observed+xlogy(observed, observed/mu)
            dev = np.sign(mu-observed)*np.sqrt(2*np.maximum(terms, 0))
            slope = np.divide(1.-observed/mu, dev, out=1./np.sqrt(mu),
                              where=np.abs(dev)>1e-5)
            return dev, jac*slope[:,None]

        def fun(x):
            return np.r_[evaluate(x)[0], x[4:]/NOMINAL_SPACING_SIGMA]

        def jac(x):
            return np.vstack((evaluate(x)[1], np.eye(len(x))[4:]/NOMINAL_SPACING_SIGMA))

        res = least_squares(fun, start, jac=jac, bounds=(self.lower,self.upper), x_scale="jac",
                            ftol=1e-8, xtol=1e-8)
        if not res.success:
            raise RuntimeError(res.message)
        return res.x

    def metrics(self, x):
        def shape(e):
            return np.exp(-.5*((e-self.centers(x))/x[2])**2) @ self.ratios
        if self.triplet:
            mode = minimize_scalar(lambda e: -shape(e), bounds=(x[1]-x[2], x[1]+x[2]),
                                   method="bounded").x
            half = shape(mode)/2
            # Total weak-line intensity is < 0.18 of the main line; scan outwards
            # for the connected crossings even when the weak components separate.
            v = np.linspace(mode-8*x[2], mode+8*x[2], 129)
            above = np.array(np.exp(-.5*((v[:,None]-self.centers(x))/x[2])**2) @ self.ratios >= half)
            crossings = np.where(above[1:] != above[:-1])[0]
            left, right = crossings[crossings<64][-1], crossings[crossings>=64][0]
            roots = [brentq(lambda e: shape(e)-half, v[j], v[j+1]) for j in (left, right)]
            width = roots[1]-roots[0]
        else:
            mode, width = x[1], np.sqrt(8*np.log(2))*x[2]
        return np.array([mode, width, 100*width/mode])


def bin_replicas(e, sigma, edges, weights):
    if sigma.max()==0:
        idx = np.searchsorted(edges, e, side="right")-1
        ok = (idx>=0) & (idx<len(edges)-1)
        return np.array([np.bincount(idx[ok], weights=w[ok], minlength=len(edges)-1) for w in weights])
    cdf = ndtr((edges[None,:]-e[:,None])/sigma[:,None])
    return weights @ np.diff(cdf, axis=1)


def analyze(args):
    source, field, root, old, nrep = args
    views, _ = samples(root, old, source, field)
    reference = pd.read_csv(root/"enc-red25-results/metrics.csv").set_index(["source","field_V_cm","component","ENC_e","mode"])
    rng = np.random.default_rng(SEED)
    def weights():
        return np.vstack((np.ones(10000),rng.multinomial(10000,np.full(10000,.0001),size=nrep))).astype("f")
    tagged_w, mono_w = weights(), weights()
    rows, curves = [], []
    for view, charges, sel in views:
        triplet = view in (FULL, FAMILY)
        q = charges[sel]
        w = (mono_w if view==MONO else tagged_w)[:, sel]
        for enc in ENC:
            hit = q>5*enc
            nh = hit.sum(1)
            assert nh.min()>0
            e = (q*hit).sum(1)*W/1000
            lo, hi = fit_window(source,triplet,enc)
            edges = np.arange(lo,hi+1,2.)
            model = PeakModel(edges,triplet,5400. if source=="assembly" else 5486.)
            for noise in (False,True):
                mode = "threshold+noise" if noise else "threshold only"
                if enc or not noise:
                    sigma = enc*W/1000*np.sqrt(nh) if noise else np.zeros_like(e)
                    counts = bin_replicas(e,sigma,edges,w)
                    pars = model.fit(counts[0], model.start)
                    fitted = np.array([model.metrics(pars)]+[model.metrics(model.fit(c,pars)) for c in counts[1:]])
                    direct = np.array([peak_metrics(v) for v in density(e,np.where(sigma>0,sigma,BANDWIDTH),w)])
                    expected = model.bins(pars)[0]
                    window_results = []
                    for extra in (-8,8):
                        extra_edges = np.arange(lo-extra,hi+extra+1,2.)
                        alt = PeakModel(extra_edges,triplet,model.start[1])
                        alt_counts = bin_replicas(e,sigma,extra_edges,w[:1])[0]
                        window_results.append(alt.metrics(alt.fit(alt_counts,pars))[-1])
                key = (source,field,view,enc,mode)
                np.testing.assert_allclose(direct[0],reference.loc[key,list(METRICS)].to_numpy(dtype=float),
                                           rtol=0,atol=.0004)
                row = dict(source=source,field_V_cm=field,component=view,ENC_e=enc,mode=mode,
                           model="three Gaussians" if triplet else "one Gaussian",lo_keV=lo,hi_keV=hi,
                           sigma_keV=pars[2],single_FWHM_keV=pars[2]*np.sqrt(8*np.log(2)),
                           flat_events_per_keV=pars[3],bootstrap_replicas=nrep,
                           reduced_window_R_pct=window_results[0],expanded_window_R_pct=window_results[1])
                for line,center,ratio in zip((5486,5443,5388),model.centers(pars),model.ratios):
                    row[f"center_{line}_keV"] = center
                    row[f"area_{line}"] = pars[0]*ratio
                for name,values in (("fit",fitted),("direct",direct),("fit_minus_direct",fitted-direct)):
                    for j,metric in enumerate(METRICS):
                        row[f"{name}_{metric}"] = values[0,j]
                        row[f"{name}_{metric}_stat"] = values[1:,j].std(ddof=1)
                rows.append(row)
                curves.append(pd.DataFrame(dict(**dict(zip(("source","field_V_cm","component","ENC_e","mode"),key)),
                    energy=edges[:-1]+1,observed=counts[0],predicted=expected)))
    return pd.DataFrame(rows),pd.concat(curves)


def plot(rows, curves, out):
    with PdfPages(out/"enc-peak-fits.pdf") as pdf:
        for view in VIEWS:
            for source in ("assembly","exit"):
                for mode in ("threshold+noise","threshold only"):
                    fig,axs=plt.subplots(5,2,figsize=(11,12),sharex=True,layout="constrained")
                    fig.suptitle(f"{view}   ·   {source}   ·   {mode}\nNe/CO₂ (90:10), 800 mbar | central 25 pads",fontsize=15)
                    for i,enc in enumerate(ENC):
                        for j,field in enumerate(FIELDS):
                            k=(source,field,view,enc,mode)
                            c,r,ax=curves.loc[k],rows.loc[k],axs[i,j]
                            ax.stairs(c.observed,np.r_[c.energy-1,c.energy.iloc[-1]+1],color="#197197",lw=1.2,label="Spectrum")
                            ax.plot(c.energy,c.predicted,color="#ad4726",label="Fit (bin integral)")
                            if i==0:
                                ax.set_title(f"{field} V/cm")
                            ax.text(.02,.95,f"ENC {enc} e⁻\nPeak {r.fit_peak_keV:.1f} keV\nFWHM {r.fit_FWHM_keV:.1f} keV\nFit {r.fit_R_pct:.3f}%\nDirect {r.direct_R_pct:.3f}%",transform=ax.transAxes,va="top",fontsize=8)
                            ax.set_ylim(0,ax.get_ylim()[1]*1.03)
                            ax.grid(axis="y",alpha=.15)
                    axs[0,1].legend(loc="upper right",fontsize=8)
                    fig.supxlabel("Reconstructed energy (keV)")
                    fig.supylabel("Events per 2 keV")
                    pdf.savefig(fig)
                    plt.close(fig)
    with PdfPages(out/"enc-fit-resolution.pdf") as pdf:
        for view in VIEWS:
            fig,axs=plt.subplots(2,2,figsize=(10,7),layout="constrained",sharex=True)
            fig.suptitle(f"{view}   ·   Ne/CO₂ (90:10), 800 mbar")
            for i,source in enumerate(("assembly","exit")):
                for j,field in enumerate(FIELDS):
                    ax=axs[i,j]
                    for mode,mark in (("threshold+noise","o"),("threshold only","s")):
                        for method,color,ls in (("fit","#b34e29","-"),("direct","#116e93","--")):
                            r=rows.xs((source,field,view,mode),level=(0,1,2,4)).sort_index()
                            ax.errorbar(r.index,r[f"{method}_R_pct"],yerr=r[f"{method}_R_pct_stat"],fmt=mark,
                                       ls=ls,color=color,mfc=color if mode=="threshold+noise" else "white",
                                       label=f"{method}, {mode}",capsize=2,ms=4,lw=1)
                    ax.set_title(f"{source}   ·   {field} V/cm");ax.grid(axis="y",alpha=.2)
            axs[0,0].legend(fontsize=8);fig.supxlabel("Single-channel ENC (e⁻ RMS)")
            fig.supylabel("Main-peak FWHM / mode (%)");pdf.savefig(fig);plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("root","old","out"):
        p.add_argument(key,type=Path)
    p.add_argument("--replicas",type=int,default=199)
    args=p.parse_args()
    jobs=[(s,f,args.root,args.old,args.replicas) for s in ("assembly","exit") for f in FIELDS]
    with ProcessPoolExecutor(max_workers=4) as pool:
        parts=list(pool.map(analyze,jobs))
    keys=["source","field_V_cm","component","ENC_e","mode"]
    rows=pd.concat([r for r,_ in parts]).set_index(keys).sort_index()
    curves=pd.concat([c for _,c in parts]).set_index(keys).sort_index()
    assert len(rows)==160 and rows.index.is_unique
    args.out.mkdir(parents=True,exist_ok=True)
    rows.to_csv(args.out/"enc-peak-fits.csv")
    plot(rows,curves,args.out)
