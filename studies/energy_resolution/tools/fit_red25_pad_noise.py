"""Test an ENC-folded mono-alpha template against independent bore-exit events."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.special import ndtr, xlogy

from .am241_pads import W
from .fit_red25_enc import PeakModel, fit_window
from .red25_enc_study import density, peak_metrics


def expected_bins(edges, centers, widths, shift=0.):
    # Difference of event CDFs integrates the electronics response over each bin.
    return np.diff(ndtr((edges[None, :] - centers[:, None] - shift) / widths[:, None]), axis=1).sum(axis=0)


def fold_fit(edges, centers, widths, observed):
    def expected(shift):
        counts = expected_bins(edges, centers, widths, shift)
        scale = observed.sum() / counts.sum()
        return scale, scale*counts

    def loss(shift):
        _, model = expected(shift)
        return np.sum(model-xlogy(observed, np.maximum(model, 1e-15)))

    opt = minimize_scalar(loss, bounds=(-15., 15.), method="bounded")
    if not opt.success or abs(opt.x) > 14.99:
        raise RuntimeError("Energy-offset fit did not converge inside the fit range")
    norm, counts = expected(opt.x)
    return opt.x, norm, counts


def run(pads, out):
    out.mkdir(parents=True, exist_ok=True)
    with np.load(pads) as z:
        assert z["red25"].sum() == 25 and len(np.unique(z["event_id"])) == 10000
        q = z["pad_counts"][np.argsort(z["event_id"])][:, z["red25"]]
    halves = np.array_split(np.random.default_rng(241126).permutation(len(q)), 2)
    rows = []
    fig, axes = plt.subplots(2, 2, figsize=(10, 6.8), layout="constrained",
                             gridspec_kw=dict(height_ratios=(2.6, 1)))
    for enc in (30, 80, 100, 200):
        hit = q > 5*enc
        nhit = hit.sum(axis=1)
        assert np.all(nhit > 0)
        energy = (q*hit).sum(axis=1)*W/1000
        widths = enc*W/1000*np.sqrt(nhit)
        lo, hi = fit_window("exit", False, enc)
        edges = np.arange(lo, hi+1, 2.)
        for fold in (0, 1):
            train, test = halves[fold], halves[1-fold]
            observed = expected_bins(edges, energy[test], widths[test])
            offset, scale, fit_bins = fold_fit(edges, energy[train], widths[train], observed)
            gaussian = PeakModel(edges, False, 5486.)
            p = gaussian.fit(observed, gaussian.start)
            gaussian_counts = gaussian.bins(p)[0]
            curves = [density(energy[ix], widths[ix], np.ones((1,len(ix)),dtype="f"))[0]
                      for ix in (test,train)]
            direct, template = (peak_metrics(c) for c in curves)
            single = gaussian.metrics(p)
            rows.append(dict(ENC_e=enc,template_fold=fold,events_template=len(train),
                        events_test=len(test),fit_lo_keV=lo,fit_hi_keV=hi,
                        energy_offset_keV=offset,relative_norm=scale,
                        direct_mode_keV=direct[0],direct_fwhm_keV=direct[1],
                        gaussian_mode_keV=single[0],gaussian_fwhm_keV=single[1],
                        template_prefit_mode_keV=template[0],folded_mode_keV=template[0]+offset,
                        folded_fwhm_keV=template[1],
                        gaussian_residual_rms_per_bin=np.sqrt(np.mean((gaussian_counts-observed)**2)),
                        folded_residual_rms_per_bin=np.sqrt(np.mean((fit_bins-observed)**2))))
            if fold==0 and enc in (100,200):
                col=int(enc==200)
                ax, residual=axes[:, col]
                ax.stairs(observed,edges,label="Held-out spectrum",color="#176492",lw=1.7)
                for a,label,color,style in [(fit_bins,"Pad-noise template","#087f68","-"),
                                            (gaussian_counts,"Single Gaussian + constant","#bf561a","--")]:
                    ax.plot(edges[:-1]+1,a,label=label,color=color,ls=style,lw=1.65)
                    residual.plot(edges[:-1]+1,a-observed,color=color,ls=style,lw=1.65)
                ax.set_title(f"ENC = {enc} e⁻ RMS");ax.legend(fontsize=8)
                residual.axhline(0,lw=.7,color=".45")
                residual.set_xlabel("Reconstructed energy (keV)")
                for panel in (ax,residual): panel.grid(axis="y",alpha=.18)
                if not col:
                    ax.set_ylabel("Events per 2 keV");residual.set_ylabel("Fit − spectrum\n(events per bin)")
    fig.suptitle("5.486 MeV mono-alpha at bore exit  ·  Ne/CO₂ (90:10), 800 mbar, 60 V/cm\n"
                 "5,000 template events and 5,000 independent spectrum events",fontsize=13)
    fig.savefig(out/"pad-noise-closure.pdf")
    plt.close(fig)
    pd.DataFrame(rows).to_csv(out/"pad-noise-closure.csv",index=False)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pads", type=Path, help="Ne-0.8bar-60Vcm.npz in pads/exit_5486")
    parser.add_argument("out", type=Path)
    args=parser.parse_args()
    run(args.pads, args.out)
