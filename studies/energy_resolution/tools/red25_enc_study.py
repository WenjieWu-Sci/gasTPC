"""Red-frame ENC scan. Invoke from the repository root with python -m."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.signal import find_peaks
from scipy.special import ndtr

from .fit_red25_spectra import FAMILY, FULL, MONO
from .report_am241 import ordered_layout, read_sample, SOURCE
from .am241_pads import W

ENC = (0, 30, 80, 100, 200)
TRUTH = "All products, true 5486"
GRID = np.arange(5150., 5555.01, .5)
METRICS = ("peak_keV", "FWHM_keV", "R_pct")
BANDWIDTH = 2.
SEED = 24125


def peak_metrics(curve):
    """Parabolic mode and linearly interpolated nearest half-height crossings."""
    i = np.argmax(curve)
    y = curve[i-1:i+2]
    dx = GRID[1]-GRID[0]
    offset = .5*(y[0]-y[2])/(y[0]-2*y[1]+y[2])
    mode = GRID[i]+dx*offset
    half = .5*(y[1]+.25*(y[2]-y[0])*offset)
    below = np.flatnonzero(curve < half)
    left, right = below[below<i][-1], below[below>i][0]
    def crossing(j):
        return GRID[j]+dx*(half-curve[j])/(curve[j+1]-curve[j])
    width = crossing(right-1)-crossing(left)
    return np.array([mode, width, 100*width/mode])


def density(energy, sigma, weights):
    # Positive ENC uses the physical event PDF directly, with no estimator kernel.
    z = (GRID[None,:]-energy[:,None])/sigma[:,None]
    kernels = np.exp(-.5*z*z)/(sigma[:,None]*np.sqrt(2*np.pi))
    return weights @ kernels.astype(np.float32)


def full_hist(energy, sigma, denominator):
    edges = np.arange(-100., 6202., 2.)
    if np.all(sigma==0):
        counts = np.histogram(energy, edges)[0]
    else:
        counts = np.zeros(len(edges)-1)
        for start in range(0,len(energy),200):
            sl = slice(start,start+200)
            cdf = ndtr((edges[None,:]-energy[sl,None])/sigma[sl,None])
            counts += np.diff(cdf,axis=1).sum(axis=0)
    np.testing.assert_allclose(counts.sum(),len(energy),atol=1e-5)
    return pd.DataFrame(dict(low_keV=edges[:-1], count_per_2keV=counts,
                             probability_per_keV=counts/(2*denominator)))


def samples(root, old, source, field):
    layout = ordered_layout()
    q, _, n, ids = read_sample(root,"tagged",source,field,layout)
    catalog = pd.read_csv(root/"tagged"/source/"events.csv").set_index("event_id")
    assert catalog.index.is_unique and len(np.unique(ids))==n==10000
    assert catalog.loc[ids,"entered"].eq(1).all()
    red = layout.red_frame.to_numpy()
    assert red.sum()==25
    order = np.argsort(ids)
    branch = catalog.loc[ids[order],"alpha_birth_keV"].round().to_numpy()
    q = q[order][:,:,red]
    total = q.sum(axis=1)
    slug = "assembly" if source=="assembly" else "exit_5486"
    with np.load(old/"pads"/slug/f"Ne-0.8bar-{field}Vcm.npz") as z:
        assert set(z["channel"][z["red25"]])==set(layout.index[red])
        assert len(np.unique(z["event_id"]))==n
        mono = z["pad_counts"][np.argsort(z["event_id"])][:,z["red25"]]
    return [(MONO,mono,np.ones(n,bool)),(FAMILY,q[:,0],np.ones(n,bool)),
            (FULL,total,np.ones(n,bool)),(TRUTH,total,branch==5486)], branch


def mixture(curve, energy, branch):
    mids = [np.median(energy[branch==line]) for line in (5443,5486)]
    split = np.mean(mids)
    indices = find_peaks(curve)[0]
    options = indices[(GRID[indices]>mids[0]-18)&(GRID[indices]<split)]
    main = np.argmax(curve)
    if len(options)==0 or main<=options[-1]:
        return dict(secondary_max=False, valley_depth_fraction=0.)
    sec = options[np.argmax(curve[options])]
    valley = sec+np.argmin(curve[sec:main+1])
    return dict(secondary_max=True, secondary_keV=GRID[sec], valley_keV=GRID[valley],
                valley_depth_fraction=1-curve[valley]/curve[sec])


def run(root,old,out,replicas):
    out.mkdir(parents=True,exist_ok=False)
    ref = pd.read_csv(root/"report"/"red25-spectra.csv")
    results, spectra, shape, mixing, sensitive, hitcounts = [],[],[],[],[],[]
    rng = np.random.default_rng(SEED)
    # Same bootstrap event multiplicities at every ENC and mode; mono is independent.
    def weights():
        return np.vstack([np.ones(10000),rng.multinomial(10000,np.ones(10000)/10000,
                                                         size=replicas)]).astype("f")
    tagged_w, mono_w = weights(), weights()
    for source in SOURCE:
        for field in (60,100):
            views, branch = samples(root,old,source,field)
            for view,charges,selection in views:
                q = charges[selection]
                n = len(q)
                weights_view = (mono_w if view==MONO else tagged_w)[:,selection]
                for enc in ENC:
                    keep = q>5*enc
                    hits = keep.sum(axis=1)
                    retained = hits>0
                    energy = (q*keep).sum(axis=1)[retained]*W/1000
                    sigma = W/1000*enc*np.sqrt(hits[retained])
                    weights_kept = np.ascontiguousarray(weights_view[:,retained])
                    base = dict(source=source,field_V_cm=field,component=view,ENC_e=enc)
                    hitcounts.append(pd.DataFrame(dict(**base,Nhit=np.arange(26),
                           events=np.bincount(hits,minlength=26))))
                    for noise in (False,True):
                        mode = "threshold+noise" if noise else "threshold only"
                        key = dict(**base,mode=mode)
                        phys = sigma if noise else np.zeros_like(sigma)
                        bw = 0. if noise and enc else BANDWIDTH
                        # Reuse threshold-only estimates for the identical zero ENC case.
                        if not(noise and enc==0):
                            curve = density(energy, np.hypot(phys,bw), weights_kept)
                            metric = np.array([peak_metrics(row) for row in curve])
                            hist = full_hist(energy,phys,n)
                        if enc==0 and not noise:
                            zero = metric
                            if view!=TRUTH:
                                expected = ref[(ref.source==source)&(ref.field_V_cm==field)&
                                               (ref.component==view)].sort_values("low_keV")
                                mid = hist[(hist.low_keV>=0)&(hist.low_keV<6000)]
                                # Preserve historical unit conversion order at bin boundaries.
                                legacy = q.sum(axis=1)*W/1000
                                np.testing.assert_array_equal(np.histogram(legacy,np.arange(0,6002,2))[0],
                                                              expected.count_per_2keV)
                                recorded = expected.count_per_2keV.to_numpy().copy()
                                recorded[0] -= np.count_nonzero(~retained)
                                np.testing.assert_array_equal(mid.count_per_2keV,recorded)
                        if not noise:
                            thresh = metric
                            for bw_test in (1.,3.):
                                smooth = density(energy,np.full(len(energy),bw_test),weights_kept[:1])[0]
                                sensitive.append(dict(**key,bandwidth_keV=bw_test,
                                                      **dict(zip(METRICS,peak_metrics(smooth)))))
                        hist_out = hist.assign(**key)
                        spectra.append(hist_out)
                        shape.append(pd.DataFrame(dict(**key,energy_keV=GRID,
                                          probability_per_keV=curve[0]/n,estimator_bw_keV=bw)))
                        if source=="exit" and view==FULL:
                            mixing.append(dict(**key,**mixture(curve[0],energy,branch[retained])))
                        mean_noise_var = np.mean(phys**2)
                        var = np.var(energy)
                        centers = hist.low_keV.to_numpy()+1
                        h = hist.count_per_2keV
                        bin_mean = np.average(centers,weights=h)
                        bin_var = np.average((centers-bin_mean)**2,weights=h)
                        row = dict(**key,denominator=n,retained=retained.sum(),
                                   efficiency=retained.mean(),mean_Nhit=hits.mean(),
                                   rms_Nhit=np.std(hits),mean_energy_keV=energy.mean(),
                                   charge_variance_keV2=var,mean_noise_variance_keV2=mean_noise_var,
                                   mixture_variance_keV2=var+mean_noise_var,
                                   binned_variance_keV2=bin_var,estimator_bw_keV=bw)
                        for prefix,values in [("",metric),("delta_zero_",metric-zero),
                                              ("delta_threshold_",metric-thresh)]:
                            for m,v in zip(METRICS,values.T):
                                row[prefix+m]=v[0]
                                row[prefix+m+"_stat"]=np.std(v[1:],ddof=1)
                        results.append(row)
            print(source,field,"complete",flush=True)
    for filename,tables in [("metrics",results),("exit-mixing",mixing),("bandwidth",sensitive)]:
        pd.DataFrame(tables).to_csv(out/(filename+".csv"),index=False)
    for filename,tables in [("spectra",spectra),("peak-density",shape),("hit-counts",hitcounts)]:
        pd.concat(tables).to_csv(out/(filename+".csv.gz"),index=False,
                                 float_format="%.10g")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("root","old","out"):
        p.add_argument(arg,type=Path)
    p.add_argument("--replicas",type=int,default=399)
    run(**vars(p.parse_args()))
