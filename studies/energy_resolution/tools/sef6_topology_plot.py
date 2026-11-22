"""Figures for the contained-Q event topology comparison."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from studies.energy_resolution.tools.sef6_topology import VARS

BLUE,ORANGE,GREY = "#006da8","#ba4a00","#475569"


def hist(ax,x,bins,label,color,ls="-"):
    ax.hist(x,bins=bins,density=True,histtype="step",linewidth=1.65,color=color,linestyle=ls,label=label)


def finish(fig,out,name):
    fig.savefig(out/(name+".pdf"),bbox_inches="tight")
    fig.savefig(out/(name+".png"),dpi=135,bbox_inches="tight")
    plt.close(fig)


def distributions(a,s,t,out):
    fig,axs=plt.subplots(2,3,figsize=(13,7.5),layout="constrained")
    ang,en,ch,xy,rad,z=axs.flat
    for ax,col,bins,label in [(ang,"angle",np.arange(0,181,6),"Opening angle (deg)"),
                             (rad,"r2",np.linspace(0,1,26),"Vertex radius squared / R²"),
                             (z,"z0_mm",np.linspace(-800,800,33),"Vertex z (mm)")]:
        hist(ax,a[col],bins,"Generated 2e",GREY,"--")
        hist(ax,s[col],bins,"Selected 2e",BLUE)
        ax.set(xlabel=label,ylabel="Probability density")
        ax.legend(loc="best",frameon=False)
    for col,color in [("T1",BLUE),("T2",ORANGE)]:
        for sample,ls,tag in [(a,"--","generated"),(s,"-","selected")]:
            hist(en,sample[col],np.linspace(0,3e3,31),f"{col}, {tag}",color,ls)
    en.set(xlabel="Initial electron kinetic energy (keV)",ylabel="Probability density (keV⁻¹)")
    en.legend(frameon=False,fontsize=8)
    bins=np.arange(min(s.M.min(),t.M.min())-.5,max(s.M.max(),t.M.max())+1.5,1)
    for group,label,color in [(s,"Selected 2e",BLUE),(t,"Selected 1e",ORANGE)]:
        hist(ch,group.M,bins,label,color)
    ch.set(xlabel="Channels per selected event",ylabel="Fraction per integer channel count")
    ch.legend(frameon=False)
    h=xy.hist2d(s.x0_mm,s.y0_mm,bins=25,range=[[-445,445],[-445,445]],cmap="Blues")
    xy.add_patch(plt.Circle((0,0),445,fill=False,color=GREY,lw=.9))
    fig.colorbar(h[3],ax=xy,label="Selected 2e events / bin",shrink=.8)
    xy.set(xlabel="Vertex x (mm)",ylabel="Vertex y (mm)",aspect="equal")
    for ax,title in zip(axs.flat,["Electron opening angle","Energy sharing (generator labels)",
                                 "Readout multiplicity","Selected vertices","Radial distribution",
                                 "Axial distribution"]):
        ax.set_title(title)
    fig.suptitle(f"SeF₆ at 2997.9 keV  |  {len(a):,} generated double-electron events, {len(s):,} selected")
    finish(fig,out,"sef6-topology-distributions")


def widths_plot(data,out):
    fig,axs=plt.subplots(2,2,figsize=(10.5,6.8),sharey=True,layout="constrained")
    for ax,(var,label) in zip(axs.flat,VARS.items()):
        rows=data["quartiles"][var]
        x=np.array([r["x"] for r in rows])
        for enc,off,color in [(30,-.012,BLUE),(75,.012,ORANGE)]:
            points=[r[enc] for r in rows]
            y=np.array([p["value"] for p in points])
            ci=np.array([p["ci"] for p in points])
            loc=x+off*(x.max()-x.min())
            ax.vlines(loc,ci[:,0],ci[:,1],color=color)
            ax.plot(loc,y,"o-",lw=1.25,ms=4,label=f"ENC {enc} e⁻ RMS",color=color)
        ax.set_xlabel(label)
        ax.grid(axis="y",alpha=.18)
    for ax in axs[:,0]:
        ax.set_ylabel("Main-peak FWHM / peak (%)")
    axs[0,0].legend(frameon=False)
    fig.suptitle("Double electrons  |  Quartile groups, direct peak widths and pointwise 95% intervals")
    finish(fig,out,"sef6-topology-widths")
