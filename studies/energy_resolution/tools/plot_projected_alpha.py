"""Compare projected alpha ranges and depth-dependent gas deposition for paired sources."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def render(root):
    out=root/"trajectory-report"
    out.mkdir(exist_ok=True)
    summaries,profiles,ranges=[],[],[]
    figures=[plt.subplots(2,3,figsize=(12,6.7),layout="constrained",sharex="row",sharey="row")
             for _ in range(3)]
    for row,gas in enumerate(("Ne","Ar")):
        extent = [-1,1]
        for col,mbar in enumerate((800,900,1000)):
            name=f"{gas}-{mbar/1000:g}bar"
            selections=json.loads((root/"assembly"/name/"selection.json").read_text())
            for scenario,label,color,ls in [("assembly","Flush assembly","#23669a","-"),
                                             ("exit_5486","5.486 MeV at exit","#bb4d26","--")]:
                point=root/scenario/name/"projection-summary"
                meta=json.loads((point/"checks.json").read_text())
                ids=dict(gas=gas,pressure_abs_mbar=mbar,source=scenario)
                summaries.append(dict(**ids,**meta,**selections))
                ev=pd.read_csv(point/"events.csv")
                df=pd.read_csv(point/"profile.csv").assign(**ids)
                profiles.append(df)
                support=df.loc[(df.gas_edep_keV_per_mm_event>0)|(df.alpha_path_mm>0)]
                extent=[min(extent[0],support.low_mm.min()-1),max(extent[1],support.high_mm.max()+1)]
                h,edges=np.histogram(ev.primary_max_projection_mm,bins=np.arange(0,251,.5))
                assert h.sum()==len(ev)==meta["sample"]
                ranges.append(pd.DataFrame(dict(low_mm=edges[:-1],high_mm=edges[1:],events=h,
                                                  probability=h/len(ev))).assign(**ids))
                a=figures[0][1][row,col]
                # Suppress empty bins on the logarithmic probability axis.
                a.stairs(np.where(h>0,h/len(ev),np.nan),edges,baseline=None,label=label,
                         color=color,linestyle=ls)
                a.set_yscale("log")
                a.set_ylim(.6/len(ev),1)
                a.set_xlim(0,92 if gas=="Ne" else 61)
                assert ev.primary_max_projection_mm.max()<a.get_xlim()[1]
                centers=df.low_mm+.5
                for i,key in [(1,"gas_edep_keV_per_mm_event"),(2,"alpha_keV_per_mm_path")]:
                    a=figures[i][1][row,col]
                    a.plot(centers,df[key],label=label,color=color,ls=ls,lw=1.4)
                    if i==1:
                        a.fill_between(centers,df[key]-df.gas_edep_SE,df[key]+df.gas_edep_SE,
                                       color=color,alpha=.12)
                    a.set_xlim(*extent)
            for _,axes in figures:
                axes[row,col].set_title(f"{gas}/CO₂ (90:10)   ·   {mbar} mbar")
                axes[row,col].grid(alpha=.21)
    settings=[
        ("projected-range","Maximum primary α projection [mm]","Probability per 0.5 mm bin",
         "Maximum primary α projection along its entry direction"),
        ("gas-depth-deposit","Depth along entry direction [mm]","Mean gas deposit [keV/mm per entry]",
         "Active-gas deposit from all tracks   ·   1 mm bins, band = ±1 MC standard error"),
        ("alpha-path-stopping","Depth along entry direction [mm]","Primary α deposit / path [keV/mm]",
         "Primary α deposited energy divided by accumulated α path length in each depth bin")]
    for (fig,axes),(stem,x,y,title) in zip(figures,settings):
        fig.suptitle(title,fontsize=14)
        fig.supxlabel(x)
        fig.supylabel(y)
        axes[0,0].legend(loc="upper left",fontsize=8)
        fig.savefig(out/(stem+".pdf"))
        fig.savefig(out/(stem+".png"),dpi=155)
        plt.close(fig)
    pd.DataFrame(summaries).to_csv(out/"trajectory-summary.csv",index=False)
    pd.concat(profiles).to_csv(out/"depth-profiles.csv",index=False)
    pd.concat(ranges).to_csv(out/"range-distributions.csv",index=False)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root",type=Path)
    render(cli.parse_args().root)
