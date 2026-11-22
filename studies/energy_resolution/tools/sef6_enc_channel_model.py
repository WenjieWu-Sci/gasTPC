"""Compare peak FWHM with the Fano and channel-noise budget on the frozen ENC scan."""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize_scalar

from studies.energy_resolution.pilot_response import sha256
from studies.energy_resolution.spectrum_width import BinnedSpectrum, exact_width, ratio
from studies.energy_resolution.tools.analyze_sef6 import GRID, Q, W
from studies.energy_resolution.tools.sef6_topology import energy

FANO = .19
K = 2*np.sqrt(2*np.log(2))
COLORS = {"double":"#0072B2", "single":"#B84D0A"}


def mixture_width(base, noise_sd):
    # Conditional event Gaussian convolved with the common, expected Scott KDE kernel.
    h2 = (base.var(ddof=1) + np.mean(noise_sd**2)) * len(base)**(-.4)
    sd = np.sqrt(h2+noise_sd**2)
    def density(e):
        return np.mean(np.exp(-.5*((e-base)/sd)**2)/sd)
    axis = np.linspace(base.min()-7*sd.max(),base.max()+7*sd.max(),321)
    pdf = np.array([density(e) for e in axis])
    k = pdf.argmax()
    peak = minimize_scalar(lambda e:-density(e),bounds=(axis[k-1],axis[k+1]),method="bounded").x
    half = density(peak)/2
    edges = np.flatnonzero((pdf[1:]>half)!=(pdf[:-1]>half))
    assert len(edges)==2
    roots = [brentq(lambda e:density(e)-half,axis[i],axis[i+1]) for i in edges]
    return ratio(peak,*roots)


def summarize(double_dir,single_dir,scan,output,trials):
    frame = pd.read_csv(scan)
    assert np.array_equal(frame.ENC_e_RMS, GRID)
    check_enc = [75,90,160]
    differences = np.zeros((trials,len(check_enc)))
    for name,directory,meta,seed in [("single",single_dir,"summary.json",83205),("double",double_dir,"results.json",71027)]:
        assert sha256(directory/"paired.csv")==json.loads((directory/meta).read_text())["paired_sha256"]
        events = pd.read_csv(directory/"paired.csv")
        assert len(events)==10000 and set(events.status)=={"OK"}
        base = energy(events,0)
        channels = events.M.to_numpy()
        unit_sd = W*np.sqrt(channels)
        theory = 100*K*np.sqrt(FANO*W*Q + (W*GRID)**2*channels.mean())/Q
        actual = [energy(events,enc) for enc in GRID]
        frame[name+"_sample_RMS_equivalent_pct"] = [100*K*x.std(ddof=1)/x.mean() for x in actual]
        frame[name+"_channel_theory_pct"] = theory
        frame[name+"_noise_averaged_peak_pct"] = [mixture_width(base,enc*unit_sd) for enc in GRID]
        assert abs(frame[name+"_noise_averaged_peak_pct"].iloc[0]-frame[name+"_FWHM_pct"].iloc[0])<1.e-6
        weights=np.ones(len(base))
        for enc in check_enc:
            x=energy(events,enc)
            value=BinnedSpectrum(x).evaluate(weights)[0]
            saved=frame.loc[frame.ENC_e_RMS==enc,name+"_FWHM_pct"].item()
            assert abs(value-saved)<.001
        rng=np.random.default_rng(seed)
        sign=1 if name=="single" else -1
        for i in range(trials):
            noise=unit_sd*rng.standard_normal(len(base))
            for j,enc in enumerate(check_enc):
                differences[i,j]+=sign*BinnedSpectrum(base+enc*noise).evaluate(weights)[0]
    output.mkdir(parents=True,exist_ok=True)
    basename=output/"sef6-enc-channel-model"
    frame.to_csv(basename.with_suffix(".csv"),index=False)
    checks=[]
    for enc,samples in zip(check_enc,differences.T):
        assert np.isfinite(samples).all()
        obs=frame.loc[frame.ENC_e_RMS==enc,"single_minus_double_pp"].item()
        checks.append(dict(enc=enc,trials=trials,observed_pp=obs,mean_pp=samples.mean(),
                           low95_pp=np.quantile(samples,.025),high95_pp=np.quantile(samples,.975),
                           inverted_fraction=(samples<0).mean(),at_or_below_observed=(samples<=obs).mean()))
    pd.DataFrame(checks).to_csv(output/"sef6-enc-noise-redraws.csv",index=False)
    plot(frame,basename)


def plot(f,basename):
    fig,(ax,diff)=plt.subplots(2,1,figsize=(8.6,6.9),sharex=True,layout="constrained",
                               gridspec_kw={"height_ratios":[2.1,1]})
    x=f.ENC_e_RMS.to_numpy()
    for name,marker in [("double","o"),("single","s")]:
        color=COLORS[name]
        ax.plot(x,f[name+"_FWHM_pct"],color=color,marker=marker,ms=4,mfc="white",
                label=name.capitalize()+" electron · spectrum")
        ax.plot(x,f[name+"_channel_theory_pct"],color=color,ls="--",lw=1.8,
                label=name.capitalize()+" electron · theory")
    ax.axhline(1,color=".45",lw=.85,ls=":")
    ax.legend(frameon=False,loc="upper left",fontsize=9.6)
    ax.set(ylabel="Energy resolution (%)",ylim=(0,None))
    diff.axhline(0,color=".45",ls=":",lw=.85)
    diff.fill_between(x,f.diff_low95_pp,f.diff_high95_pp,color=".55",alpha=.22,lw=0)
    diff.plot(x,f.single_minus_double_pp,"o-",ms=3,color="#342B43",label="Spectrum (pointwise 95% CI)")
    diff.plot(x,f.single_channel_theory_pct-f.double_channel_theory_pct,"--",color="#008064",label="Channel theory")
    diff.plot(x,f.single_noise_averaged_peak_pct-f.double_noise_averaged_peak_pct,":",lw=2.4,color="#9D457F",
              label="Noise-averaged peak FWHM")
    diff.legend(frameon=False,fontsize=8.8,loc="lower left")
    diff.set(xlabel="Single-channel ENC (e⁻ RMS)",ylabel="Single − double\n(percentage points)",xlim=(-3,163))
    for a in [ax,diff]:
        a.grid(axis="y",alpha=.15)
    fig.suptitle("SeF₆ at 2997.9 keV  |  10,000 selected events per sample")
    ax.set_title("Direct main-peak FWHM and Gaussian-equivalent Fano + channel-noise prediction",fontsize=10)
    for ext in [".png",".pdf"]:
        fig.savefig(basename.with_suffix(ext),dpi=150)
    plt.close(fig)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    for key in ("double_dir","single_dir","scan","output"):
        cli.add_argument(key,type=Path)
    args=cli.parse_args()
    summarize(args.double_dir,args.single_dir,args.scan,args.output,2000)
