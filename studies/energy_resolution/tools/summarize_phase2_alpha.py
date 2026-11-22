"""Summarize through-bore alpha efficiency, measured peak widths, and channel distributions."""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize_scalar

from studies.energy_resolution.pilot_response import sha256
from studies.energy_resolution.tools.phase2_alpha_response import W, ENC

GASES = ("Ne", "Ar", "Xe")
PRESSURES = (.5, 1, 2, 5, 10)
COLORS = ("#0072B2", "#D55E00", "#008269", "#9A5B96", "#3A4047")


def peak(base, sd_noise, bandwidth_scale=1):
    """Mode and contiguous half-height interval of the expected KDE, in keV."""
    if len(base) < 3 or np.ptp(base) == 0:
        return {}, None
    q1, q3 = np.percentile(base, [25, 75])
    spread = min(np.std(base, ddof=1), (q3-q1)/1.349)
    if spread <= 0:
        return {}, None
    # The robust base scale limits artificial broadening from low-energy wall scatters.
    h = bandwidth_scale * len(base)**(-.2) * np.hypot(spread, np.sqrt(np.mean(sd_noise**2)))
    sd = np.hypot(h, sd_noise)
    def density(x):
        return np.mean(np.exp(-.5*((x-base)/sd)**2)/sd)/np.sqrt(2*np.pi)
    x = np.linspace(base.min()-6*sd.max(), base.max()+6*sd.max(), 2049)
    y = np.array([density(v) for v in x])
    k = np.argmax(y)
    mode = minimize_scalar(lambda v: -density(v), bounds=(x[k-1], x[k+1]), method="bounded").x
    half = density(mode)/2
    crossings = np.flatnonzero(np.diff(y > half))
    left = crossings[x[crossings] < mode]
    right = crossings[x[crossings+1] > mode]
    if not len(left) or not len(right):
        return {}, (x, y)
    roots = [brentq(lambda v: density(v)-half, x[i], x[i+1]) for i in (left[-1], right[0])]
    width = roots[1]-roots[0]
    return dict(mode_keV=mode, FWHM_keV=width, R_pct=100*width/mode,
                half_height_intervals=len(crossings)//2, bandwidth_keV=h), (x, y)


def summarize(root, output, partial=False):
    output.mkdir(exist_ok=True, parents=True)
    rows, hist = [], []
    fig, axes = plt.subplots(2, 3, figsize=(12, 7), sharex=True, sharey="row", layout="constrained")
    spectra, panels = plt.subplots(3, 5, figsize=(15, 8), layout="constrained")
    fixed_fig, fixed_axes = plt.subplots(3, 5, figsize=(15, 8), layout="constrained")
    for i, gas in enumerate(GASES):
        for j, pressure in enumerate(PRESSURES):
            point = root/"events"/f"{gas}-{pressure:g}bar"
            if partial and not (point/"response-summary.json").exists():
                continue
            meta = json.loads((point/"response-summary.json").read_text())
            f = point/"phase2-response.csv"
            assert sha256(f) == meta["output_sha256"]
            ev = pd.read_csv(f)
            assert len(ev)==meta["generated"] and np.array_equal(ev.event_id,np.arange(len(ev)))
            entered = ev.entry_keV.notna()
            col = ev.status.eq("OK")
            full = ev.residual_full.eq(1)
            used = ev[col & full]
            m = used.M.to_numpy()
            base = used.qhat0.to_numpy()*W[gas]/1000.
            row = dict(gas=gas, bar=pressure, generated=len(ev), entered=sum(entered),
                       absolute_full=int(ev.absolute_full.sum()), residual_full=sum(full),
                       collected_entered=sum(col & entered), collected_residual_full=len(used),
                       absolute_full_rate=ev.absolute_full.mean(), entry_eff=entered.mean(),
                       collection_eff_given_residual_full=len(used)/sum(full) if sum(full) else None,
                       retained_rate=len(used)/len(ev), invalid_ionization_entered=sum(entered & (ev.primary < 0)),
                       M_mean=m.mean() if len(m) else None, M_median=np.median(m) if len(m) else None,
                       entry_median_keV=ev.entry_keV.median() if entered.any() else None,
                       readable_fraction_mean_entered=ev.readable_fraction.mean(),
                       ct_mm_sqrt_cm=meta["ct_mm_sqrt_cm"], ct_error_pct=meta["ct_error_pct"])
            # Observable for a fixed sum over the 49 read channels, including charge leakage.
            valid = ev.loc[entered & ev.readable_fraction.notna()]
            allq = np.rint(valid.primary * valid.readable_fraction).to_numpy()
            allbase = allq[allq > 0]*W[gas]/1000
            row["positive_fixed49_pulses"] = len(allbase)
            fx = fixed_axes[i, j]
            fx.set_title(f"{gas}   {pressure:g} bar   (n = {len(allbase)})")
            if j == 0: fx.set_ylabel("Density (MeV⁻¹)")
            if i == 2: fx.set_xlabel("Reconstructed energy (MeV)")
            if not len(allbase): fx.text(.5,.5,"No signal",transform=fx.transAxes,ha="center")
            for k, enc in enumerate(ENC):
                observable, fixed_curve = peak(allbase, np.full(len(allbase), 7*enc*W[gas]/1000))
                if fixed_curve:
                    fx.plot(fixed_curve[0]/1000, fixed_curve[1]*1000, color=COLORS[k], lw=1.25,
                            ls=["-", "--", ":"][k], label=f"{enc} e⁻")
                row.update({f"fixed49_ENC{enc}_{key}":v for key,v in observable.items()})
            ax = panels[i,j]
            ax.set_title(f"{gas}   {pressure:g} bar   (n = {len(used)})")
            for k, enc in enumerate(ENC):
                noise = np.sqrt(m)*W[gas]*enc/1000
                result, curve = peak(base, noise)
                row.update({f"ENC{enc}_{key}":v for key,v in result.items()})
                if curve:
                    ax.plot(curve[0]/1000, curve[1]*1000, color=COLORS[k], lw=1.25,
                            ls=["-", "--", ":"][k], label=f"{enc} e⁻")
            if len(used)>=3:
                for scale in (.7,1.4):
                    sens,_=peak(base,np.zeros(len(m)),scale)
                    row[f"ENC0_R_pct_bandwidth_x{scale:g}"]=sens.get("R_pct")
            elif len(used)==0:
                ax.text(.5,.5,"No selected events",transform=ax.transAxes,ha="center")
            if j==0: ax.set_ylabel("Density (MeV⁻¹)")
            if i==2: ax.set_xlabel("Reconstructed energy (MeV)")
            rows.append(row)
            channels=np.arange(50)
            for sample, vals in [("residual_full_collected_M",m), ("valid_entered_hit_M",ev.loc[entered,"M_hit"].dropna()),
                                 ("all_collected_M",ev.loc[col,"M"])]:
                counts=np.bincount(np.asarray(vals,dtype=int), minlength=50)
                assert counts.sum()==len(vals)
                for ch, count in zip(channels,counts):
                    hist.append(dict(gas=gas,bar=pressure,sample=sample,channels=ch,count=count))
                if sample!="all_collected_M" and counts.sum():
                    axis = axes[0 if sample=="residual_full_collected_M" else 1, i]
                    axis.step(channels, counts/counts.sum(), where="mid", color=COLORS[j], label=f"{pressure:g} bar")
        axes[0,i].set(title=gas, xlim=(-.5,49.5))
        axes[1,i].set_xlabel("Number of channels")
        for ax in axes[:,i]:
            if ax.lines: ax.legend(frameon=False, fontsize=8)
    axes[0,0].set_ylabel("Fraction per channel bin\nResidual-full, collected events")
    axes[1,0].set_ylabel("Fraction per channel bin\nValid events entering active gas")
    fig.suptitle("Channels needed for 99.99% charge (top) and channels receiving any charge (bottom)")
    fixed_fig.suptitle("Fixed sum over 49 channels   ·   positive-signal events   ·   noise-averaged spectra")
    first_fixed=next((ax for ax in fixed_axes.flat if ax.lines),None)
    if first_fixed is not None: first_fixed.legend(title="ENC (RMS)",frameon=False,fontsize=8)
    handles, labels = next((ax.get_legend_handles_labels() for ax in panels.flat if ax.lines),([],[]))
    if handles: next(ax for ax in panels.flat if ax.lines).legend(handles,labels,title="ENC (RMS)",fontsize=8,frameon=False)
    spectra.suptitle("Noise-averaged alpha spectra   ·   each populated panel normalized to unit area")
    pd.DataFrame(rows).to_csv(output/"phase2-alpha-pressure.csv",index=False,float_format="%.8g")
    pd.DataFrame(hist).to_csv(output/"phase2-alpha-channels.csv",index=False)
    for figure,stem in [(fig,"phase2-alpha-channels"),(spectra,"phase2-alpha-spectra"),(fixed_fig,"phase2-alpha-fixed49")]:
        figure.savefig(output/(stem+".pdf"))
        figure.savefig(output/(stem+".png"),dpi=125)
        plt.close(figure)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root",type=Path)
    cli.add_argument("output",type=Path)
    cli.add_argument("--partial",action="store_true")
    args=cli.parse_args()
    summarize(args.root,args.output,args.partial)
