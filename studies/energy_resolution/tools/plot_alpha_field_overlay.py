"""Overlay the archived field scans in separate fixed-49-channel source figures."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FuncFormatter, NullLocator

from studies.energy_resolution.tools.summarize_phase2_alpha import GASES, PRESSURES
from studies.energy_resolution.tools.phase2_alpha_response import ENC


def read_scan(path):
    df=pd.read_csv(path).query("selection=='fixed49' and population=='all'")
    keys=["scenario","gas","enc","bar"]
    index=pd.MultiIndex.from_product([["assembly","exit_5486"],GASES,ENC,PRESSURES],names=keys)
    df=df.set_index(keys)
    assert df.index.is_unique and len(df)==len(index) and index.isin(df.index).all()
    df=df.reindex(index).sort_index()
    assert np.all(df.R_pct>0) and np.isfinite(df.R_pct).all()
    return df


def plot(fixed, scaled, output):
    plt.rcParams.update({"font.size":10,"pdf.fonttype":42})
    at_one=fixed.index.get_level_values("bar")==1
    pd.testing.assert_frame_equal(fixed.loc[at_one,["n","R_pct"]],scaled.loc[at_one,["n","R_pct"]])
    for source, title in [("assembly","Actual source assembly"),("exit_5486","5.486 MeV α at bore exit")]:
        fig,axes=plt.subplots(3,3,figsize=(10.4,6.8),sharex=True,sharey="row",layout="constrained")
        ticks=[.2,.3,.5,1,2,5,10,20,50,100]
        for i,gas in enumerate(GASES):
            vals=np.r_[fixed.loc[(source,gas),"R_pct"],scaled.loc[(source,gas),"R_pct"],1.]
            lo,hi=vals.min()/1.23,vals.max()*1.27
            for j,enc in enumerate(ENC):
                ax=axes[i,j]
                ax.set(xscale="log",yscale="log",ylim=(lo,hi))
                ax.grid(axis="y",alpha=.15)
                ax.axhline(1,color="#555",ls=":",lw=1)
                for frame,style in [(fixed,dict(color="#A64510",linestyle="-",marker="o",ms=7.2,mfc="white",label="Fixed E = 75 V/cm")),
                                    (scaled,dict(color="#006B89",linestyle="--",marker="s",ms=3.6,label="Fixed E/P = 75 V/(cm·bar)"))]:
                    y=frame.loc[(source,gas,enc),"R_pct"].reindex(PRESSURES)
                    ax.plot(PRESSURES,y,lw=1.7,**style)
                ax.set_xticks(PRESSURES,[f"{x:g}" for x in PRESSURES])
                ax.set_yticks([t for t in ticks if lo<t<hi])
                ax.yaxis.set_major_formatter(FuncFormatter(lambda t,_: f"{t:g}"))
                ax.yaxis.set_minor_locator(NullLocator())
                ax.xaxis.set_minor_locator(NullLocator())
                if i==0: ax.set_title(f"ENC = {enc} e⁻ RMS")
                if j==0: ax.set_ylabel(f"{gas}\nFWHM / peak (%)")
                if i==2: ax.set_xlabel("Pressure (bar)")
        handles,labels=axes[0,0].get_legend_handles_labels()
        fig.legend(handles,labels,loc="outside upper center",ncol=2,frameon=False,
                   title=f"{title}   ·   49-channel sum   ·   Noise-averaged α peak",title_fontsize=13)
        for ext in ["png","pdf"]:
            fig.savefig(output/f"alpha-field-overlay-{source}.{ext}",dpi=155)
        plt.close(fig)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ["fixed","scaled","output"]:
        parser.add_argument(arg,type=Path)
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    plot(read_scan(args.fixed),read_scan(args.scaled),args.output)
