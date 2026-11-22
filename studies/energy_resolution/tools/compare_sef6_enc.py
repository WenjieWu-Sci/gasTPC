"""Plot the direct peak widths of the two 10k SeF6 samples on a common ENC grid."""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from studies.energy_resolution.pilot_response import sha256
from studies.energy_resolution.spectrum_width import BinnedSpectrum, exact_width
from studies.energy_resolution.tools.analyze_sef6 import GRID, crossing
from studies.energy_resolution.tools.sef6_topology import energy


def interval(x):
    return np.nanpercentile(x, [2.5, 97.5], axis=0)


def compare(double_dir, single_dir, output):
    double = json.loads((double_dir/"results.json").read_text())
    single = json.loads((single_dir/"summary.json").read_text())
    assert double["selected"] == single["selected"] == 10000
    assert double["paired_sha256"] == sha256(double_dir/"paired.csv")
    assert single["paired_sha256"] == sha256(single_dir/"paired.csv")
    assert double["bootstrap_sha256"] == sha256(double_dir/"bootstrap.npz")
    with np.load(double_dir/"bootstrap.npz") as archive:
        assert np.array_equal(archive["grid"], GRID)
        double_boot = archive["widths"]
    assert [p["enc"] for p in double["points"]] == GRID.tolist()
    d = np.array([p["dominant_R_pct"] for p in double["points"]])
    events = pd.read_csv(single_dir/"paired.csv")
    assert len(events) == 10000 and set(events.status) == {"OK"}
    assert not events.duplicated(["batch","event_id"]).any()
    spectra = [energy(events, enc) for enc in GRID]
    m = np.array([exact_width(x)["dominant_R_pct"] for x in spectra],dtype=float)
    estimators = [BinnedSpectrum(x) for x in spectra]
    assert np.allclose([est.evaluate(np.ones(len(events)))[0] for est in estimators], m, atol=.001)
    # Resample trajectories jointly across ENC and independently of the double-electron draws.
    rng = np.random.default_rng(841651)
    single_boot = np.empty_like(double_boot)
    for i in range(len(single_boot)):
        counts = np.bincount(rng.integers(len(events),size=len(events)), minlength=len(events))
        single_boot[i] = [est.evaluate(counts)[0] for est in estimators]
    assert np.isfinite(single_boot).mean(axis=0).min() > .99
    d_ci, m_ci, diff_ci = map(interval, (double_boot,single_boot,single_boot-double_boot))
    assert np.allclose(d_ci.T, [p["CI95"] for p in double["points"]])
    cuts = np.array([crossing(row) for row in single_boot])
    assert np.isfinite(cuts).mean() > .99
    output.mkdir(parents=True,exist_ok=True)
    name = output/"sef6-single-double-enc"
    columns = {"ENC_e_RMS":GRID,"double_FWHM_pct":d,"double_low95":d_ci[0],"double_high95":d_ci[1],
               "single_FWHM_pct":m,"single_low95":m_ci[0],"single_high95":m_ci[1],
               "single_minus_double_pp":m-d,"diff_low95_pp":diff_ci[0],"diff_high95_pp":diff_ci[1]}
    pd.DataFrame(columns).to_csv(name.with_suffix(".csv"), index=False)
    fig,(ax,delta) = plt.subplots(2,1,figsize=(8.2,6.0),sharex=True,layout="constrained",
                                  gridspec_kw={"height_ratios":[2.2,1]})
    for y,ci,color,marker,style,label in [
        (d,d_ci,"#0072B2","o","-","Double electron"),
        (m,m_ci,"#BA4A00","s","--","Single electron")]:
        ax.fill_between(GRID,*ci,color=color,alpha=.14,linewidth=0)
        ax.plot(GRID,y,ls=style,marker=marker,color=color,ms=4,mfc="white",label=label)
    ax.axhline(1,color=".35",ls=":",lw=1)
    ax.set(ylabel="Main-peak FWHM / peak (%)",ylim=(0,None))
    ax.legend(frameon=False,loc="upper left")
    delta.axhline(0,color=".35",ls=":",lw=1)
    delta.fill_between(GRID,*diff_ci,color="#695582",alpha=.20,linewidth=0)
    delta.plot(GRID,m-d,color="#695582",marker="o",ms=3,lw=1.3)
    delta.set(xlabel="Single-channel ENC (e⁻ RMS)",ylabel="Single − double\n(percentage points)",
              xticks=np.arange(0,161,20),xlim=(-3,163))
    fig.suptitle("SeF₆ at 2997.9 keV  |  10,000 selected events per sample")
    ax.set_title("10 bar, 400 V/cm   ·   Shading: pointwise 95% bootstrap intervals",fontsize=10)
    for a in (ax,delta):
        a.grid(axis="y",alpha=.14)
    fig.savefig(name.with_suffix(".pdf"))
    fig.savefig(name.with_suffix(".png"),dpi=155)
    plt.close(fig)
    print("1% crossings, single:",crossing(m),interval(cuts),"double:",double["threshold"],double["threshold_CI"])
    print("Grid points with difference CI excluding zero:",GRID[(diff_ci[0]>0)|(diff_ci[1]<0)])


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    for key in ("double_dir","single_dir","output"):
        cli.add_argument(key,type=Path)
    args=cli.parse_args()
    compare(args.double_dir,args.single_dir,args.output)
