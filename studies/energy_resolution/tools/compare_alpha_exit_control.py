"""Compare the two alpha-source conditions using the published noise-averaged peak estimator."""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd

from studies.energy_resolution.tools.phase2_alpha_response import W, ENC
from studies.energy_resolution.tools.summarize_phase2_alpha import GASES, PRESSURES, peak
from studies.energy_resolution.pilot_response import sha256


def charges(frame, w, selection):
    if selection == "fixed49":
        charge = (frame.primary * frame.readable_fraction).round()
        valid = frame.entry_keV.notna() & charge.gt(0)
        return pd.DataFrame(dict(energy=charge[valid]*w/1000, M=49))
    selected = frame[frame.residual_full.eq(1) & frame.status.eq("OK")]
    return pd.DataFrame(dict(energy=selected.qhat0*w/1000, M=selected.M))


def plot(frame, selection, output, field_label="75 V/cm"):
    fig, axes = plt.subplots(3,3,figsize=(10.1,7.1),sharex=True,sharey=True,layout="constrained")
    colors = ["#A54615","#006D8A"]
    for i, gas in enumerate(GASES):
        for j, enc in enumerate(ENC):
            ax=axes[i,j]
            for h, label in enumerate(["assembly","exit_5486"]):
                d=frame[(frame.gas==gas)&(frame.enc==enc)&(frame.scenario==label)&
                        (frame.selection==selection)&(frame.population=="all")]
                ax.plot(d.bar,d.R_pct,ls=["-","--"][h],color=colors[h],marker=["o","s"][h],
                        mfc=["white", colors[1]][h],ms=5,lw=1.5)
            if not any(np.isfinite(line.get_ydata()).any() for line in ax.lines):
                ax.text(.5,.5,"No measurable peak",ha="center",va="center",transform=ax.transAxes,color="#555")
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xticks(PRESSURES,["0.5","1","2","5","10"])
            ax.set_yticks([.1,.3,1,3,10,30,100])
            ax.yaxis.set_major_formatter(FuncFormatter(lambda v,_:f"{v:g}"))
            ax.grid(axis="y",which="major",alpha=.19)
            ax.axhline(1.,color="#555",lw=.7,ls=":")
            if j==0: ax.set_ylabel(f"{gas}\nFWHM / peak (%)")
            if i==2: ax.set_xlabel("Pressure (bar)")
            if i==0: ax.set_title(f"ENC = {enc} e⁻ RMS")
    for a in axes.flat:
        a.set_ylim(.08,110)
    handles=[Line2D([],[],color=colors[0],marker="o",mfc="white",label="Actual source assembly"),
             Line2D([],[],color=colors[1],ls="--",marker="s",label="5.486 MeV at bore exit")]
    title = ("Fixed sum of 49 readout channels" if selection=="fixed49" else
             "Residual energy contained and ≥99.99% charge collected")
    fig.legend(handles=handles,loc="outside upper center",frameon=False,ncol=2,
               title=f"Am-241 α at {field_label}  ·  {title}  ·  Noise-averaged spectra")
    for fmt in ("pdf","png"):
        fig.savefig(output/f"alpha-exit-{selection}.{fmt}",dpi=150)
    plt.close(fig)


def compare(baseline,target, *, reduced_field=None):
    out=target/"report"
    out.mkdir(exist_ok=True)
    rows=[]
    frozen=None if reduced_field is not None else pd.read_csv(baseline/"report/phase2-alpha-pressure.csv").set_index(["gas","bar"])
    for gas in GASES:
        w=W[gas]
        for bar in PRESSURES:
            name=f"{gas}-{bar:g}bar"
            old=baseline/"events"/name
            new=target/"events"/name
            fs=[]
            for d in (old,new):
                meta=json.loads((d/"response-summary.json").read_text())
                field = 75. if reduced_field is None else reduced_field*bar
                assert meta.get("field_V_cm",75.)==field
                assert meta["output_sha256"]==sha256(d/"phase2-response.csv")
                fs.append(pd.read_csv(d/"phase2-response.csv").set_index("event_id"))
            a,b=fs
            mapping=pd.read_csv(new/"source-event-map.csv").set_index("replay_event")
            assert b.index.equals(mapping.index)
            b.index=mapping.assembly_event
            assert b.index.is_unique and np.array_equal(b.index,a.index[a.entry_keV.notna()])
            for selection in ["fixed49","residual_collected"]:
                qa,qb=[charges(f,w,selection) for f in [a,b]]
                both=qa.index.intersection(qb.index)
                for pop in ["all","common_ids"]:
                    for scenario,full in [("assembly",qa),("exit_5486",qb)]:
                        sample=full if pop=="all" else full.loc[both]
                        base=sample.energy.to_numpy()
                        per_enc=w/1000*np.sqrt(sample.M.to_numpy())
                        for enc in ENC:
                            result,_=peak(base,per_enc*enc)
                            if frozen is not None and scenario=="assembly" and pop=="all":
                                field=("fixed49_" if selection=="fixed49" else "")+f"ENC{enc}_R_pct"
                                np.testing.assert_allclose(result.get("R_pct",np.nan),frozen.loc[(gas,bar),field],
                                                           rtol=2e-7,atol=1e-8,equal_nan=True)
                            rows.append(dict(gas=gas,bar=bar,field_V_cm=field,E_over_P_V_cm_bar=field/bar,selection=selection,population=pop,scenario=scenario,
                                             launched=len(a),transmitted=len(b),n=len(sample),enc=enc,**result))
    df=pd.DataFrame(rows)
    df.to_csv(out/"alpha-exit-comparison.csv",index=False,float_format="%.9g")
    for sel in ["fixed49","residual_collected"]:
        label="75 V/cm" if reduced_field is None else f"E/P = {reduced_field:g} V/(cm·bar)"
        plot(df,sel,out,label)
    main=df[(df.selection=="fixed49")&(df.population=="all")].pivot(index=["gas","bar"],columns=["scenario","enc"],values="R_pct")
    print(main.round(3).to_string())


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline",type=Path)
    parser.add_argument("target",type=Path)
    args=parser.parse_args()
    compare(args.baseline,args.target)
