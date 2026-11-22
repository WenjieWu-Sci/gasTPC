"""Plot the paired Se-82 energy spectra and single-channel ENC scan."""
import argparse
import json
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import gaussian_kde
from studies.energy_resolution.tools.analyze_sef6 import rows, W

def plot(directory, output):
    r=json.loads((directory/"results.json").read_text())
    records=rows(directory/"paired.csv")
    base=np.array([float(s["qhat0"])*W for s in records])
    noise=np.array([float(s["noise_sum"])*W/70 for s in records])
    fig, (left,right)=plt.subplots(1,2,figsize=(10.4,4.45),layout="constrained")
    fig.suptitle(f"⁸²SeF₆   ·   {len(records):,} selected events   ·   "
                 "890 mm active diameter   ·   900 mm readout   ·   1600 mm drift")
    points=r["points"]
    for enc,color in zip([0,30,75,90],["#24384a","#0072b2","#d55e00","#009e73"]):
        p=next(row for row in points if row["enc"]==enc)
        data=base+enc*noise
        kde=gaussian_kde(data)
        grid=np.linspace(data.min()-8,data.max()+8,600)
        left.plot(grid,kde(grid),label=f"{enc} e⁻",color=color)
        roots=p["half_crossings_keV"]
        left.plot(roots,kde(roots),marker="|",markersize=6,color=color,ls=":")
    left.set(xlabel="Reconstructed energy (keV)",ylabel="Probability density (keV⁻¹)",title="Paired energy spectra")
    left.legend(frameon=False,title="Channel ENC")
    grid=np.array([p["enc"] for p in points])
    width=np.array([p["dominant_R_pct"] for p in points])
    ci=np.array([p["CI95"] for p in points])
    right.fill_between(grid,ci[:,0],ci[:,1],color="#56b4e9",alpha=.28,label="Pointwise bootstrap 95%")
    right.plot(grid,width,"o-",ms=3,color="#0072b2",label="Main-peak FWHM / peak")
    right.plot(grid,[p["analytic_R_pct"] for p in points],ls="--",color="#d55e00",label="Gaussian variance budget")
    right.axhline(1,color="0.3",lw=.8)
    right.plot(r["threshold"],1,marker="x",color="black")
    right.set(xlabel="Single-channel ENC (e⁻ RMS)",ylabel="Relative energy width (%)",title="1% main-peak crossing")
    right.legend(frameon=False,loc="upper left",fontsize=9)
    fig.savefig(output)
    plt.close(fig)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("directory",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    plot(args.directory,args.output)
