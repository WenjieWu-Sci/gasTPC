"""Plot the saved threshold and electronics-noise scan."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pandas as pd

from .red25_enc_study import ENC, TRUTH
from .fit_red25_spectra import MONO, FULL, FAMILY
from .report_am241 import SOURCE

COLORS = ("#27384d","#0072b2","#009e73","#d55e00","#984783")
ORDER = (MONO,FAMILY,FULL,TRUTH)


def main(out):
    shape = pd.read_csv(out/"peak-density.csv.gz")
    hist = pd.read_csv(out/"spectra.csv.gz")
    metrics = pd.read_csv(out/"metrics.csv")
    with PdfPages(out/"enc-spectra.pdf") as pdf:
        for (source,field,mode),group in shape.groupby(["source","field_V_cm","mode"],sort=False):
            fig = plt.figure(figsize=(10.8,9),layout="constrained")
            grid = fig.add_gridspec(3,2,height_ratios=(.65,1,1))
            overview = fig.add_subplot(grid[0,:])
            counts = hist[(hist.source==source)&(hist.field_V_cm==field)&
                          (hist["mode"]==mode)&(hist.component==FULL)]
            for enc,color in zip(ENC,COLORS):
                shown = counts[(counts.ENC_e==enc)&(counts.low_keV>=0)&(counts.low_keV<6000)]
                h = shown.probability_per_keV.to_numpy().reshape(-1,5).mean(axis=1)
                overview.stairs(h,np.arange(0,6010,10),color=color,label=str(enc))
            overview.set(title="All prompt products · full spectrum",yscale="log",
                         ylim=(1e-7,.1),xlim=(0,6000))
            overview.legend(title="ENC (electrons RMS)",ncol=5,fontsize=9,loc="upper left")
            axes = [fig.add_subplot(grid[r,c]) for r in (1,2) for c in (0,1)]
            for ax,view in zip(axes,ORDER):
                panel = group[group.component==view]
                for enc,color in zip(ENC,COLORS):
                    line = panel[panel.ENC_e==enc]
                    ax.plot(line.energy_keV,line.probability_per_keV,color=color,label=str(enc))
                ax.set(title=view,xlim=(5280,5510) if source=="assembly" else (5330,5540),
                       ylim=(0,None))
                ax.grid(axis="y",alpha=.2)
            kernel_note = ("2 keV KDE for peak densities" if mode=="threshold only" else
                           "Peak densities: 2 keV KDE at zero ENC; physical noise PDF otherwise")
            fig.suptitle(f"{SOURCE[source]}   ·   {field} V/cm   ·   {mode}\n"
                         f"Red 25 pads · Ne/CO₂ 90:10, 800 mbar · {kernel_note}",fontsize=13)
            fig.supxlabel("Reconstructed energy (keV)")
            fig.supylabel("Probability density per tagged event (1/keV; truth subset conditional)")
            pdf.savefig(fig)
            plt.close(fig)
    with PdfPages(out/"enc-resolution.pdf") as pdf:
        for view in (FULL,TRUTH,FAMILY,MONO):
            fig,axes = plt.subplots(1,2,figsize=(10,4.8),sharey=True,layout="constrained")
            for ax,source in zip(axes,SOURCE):
                panel = metrics[(metrics.source==source)&(metrics.component==view)]
                for (field,mode),g in panel.groupby(["field_V_cm","mode"]):
                    style = "-" if mode=="threshold+noise" else "--"
                    ax.errorbar(g.ENC_e,g.R_pct,yerr=g.R_pct_stat,color=COLORS[1 if field==60 else 3],
                                ls=style,marker="o" if field==60 else "s",ms=4,capsize=2,
                                label=f"{field} V/cm · {mode}")
                ax.set(title=SOURCE[source],xticks=ENC,xlabel="ENC per pad (electrons RMS)")
                ax.tick_params(axis="x",labelsize=9)
                ax.grid(axis="y",alpha=.2)
            axes[0].set_ylabel("Connected main-peak FWHM / mode (%)")
            axes[0].legend(fontsize=8,loc="upper left",frameon=False)
            fig.suptitle(f"{view}   ·   Red 25 pads\nNe/CO₂ 90:10, 800 mbar   |   Error bars: paired event bootstrap (1 SD)")
            pdf.savefig(fig)
            plt.close(fig)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    main(p.parse_args().out)
