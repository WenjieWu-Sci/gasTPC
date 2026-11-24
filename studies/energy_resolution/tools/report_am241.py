"""Red-frame spectra, family charge violins and spatially resolved prompt gamma hits."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.collections import PatchCollection
from matplotlib.colors import LogNorm
from matplotlib.patches import RegularPolygon
import numpy as np
import pandas as pd

from studies.energy_resolution.tools.plot_alpha_pad_violins import draw_panel, ordered_layout
from studies.energy_resolution.tools.am241_pads import W, FIELDS, FAMILIES

SOURCE = {"assembly":"Actual source assembly", "exit":"Branch-energy bore exit"}
COMPONENT = ["All prompt products","Alpha and descendants","All accompanying products","Nuclear gamma and descendants"]


def read_sample(root, sample, source, field, layout):
    with np.load(root/sample/source/f"pads-{field}.npz") as z:
        ix = pd.Index(z["channel"]).get_indexer(layout.index)
        assert min(ix)>=0 and tuple(z["family"])==FAMILIES
        q = z["counts"][:,:,1:][:,:,ix]
        return q, z["counts"].sum(axis=2), int(z["denominator"]), z["event_id"]


def violin(pdf, q, layout, source, field, title, primary, ymax):
    fig=plt.figure(figsize=(15.5,9.4))
    grid=fig.add_gridspec(2,1,left=.087,right=.982,top=.83,bottom=.076,hspace=.24)
    for g in (0,1):
        keep=layout.group==g
        draw_panel(fig,grid[g],q[:,keep],layout[keep],g,ymax,bin_width=max(1,ymax//200),tick_step=ymax/5)
    leak=np.divide(q[:,~layout.readable].sum(axis=1),primary,out=np.zeros(len(q)),where=primary>0)
    p=np.percentile(100*leak,[16,50,84])
    fig.suptitle(f"{title}   ·   {field} V/cm",x=.055,y=.976,ha="left",weight="bold",fontsize=19)
    fig.text(.055,.915,f"{SOURCE[source]}     Ne/CO₂ 90:10     800 mbar     {len(q):,} alpha entries",fontsize=13)
    fig.text(.055,.867,f"Other 49 bonded pads / all primary electrons: median {p[1]:g}%  (P16–P84: {p[0]:g}%–{p[2]:g}%).    "+("Dashed line: 40,000 e⁻." if ymax>40000 else "Charge scale enlarged; channel range 40,000 e⁻."),fontsize=10)
    fig.text(.055,.025,"Violins and printed medians include positive pad charges only. Hit % includes every entry in the indicated sample. Charge before noise and clipping.",fontsize=10)
    pdf.savefig(fig);plt.close(fig)


def gamma_map(pdf,layout,hits,n,source,field,sample):
    fig,ax=plt.subplots(figsize=(10.5,8.4))
    patches=[RegularPolygon((x,y),6,radius=12/np.sqrt(3)) for x,y in layout[["x_mm","y_mm"]].to_numpy()]
    values=100*hits/n
    mapper=plt.get_cmap("YlOrRd").copy(); mapper.set_bad("#eef0f0")
    c=PatchCollection(patches,cmap=mapper,norm=LogNorm(vmin=100/n,vmax=max(values.max(),200/n)),
                      edgecolor="#53616b",linewidth=.6)
    c.set_array(np.ma.masked_equal(values,0)); ax.add_collection(c); ax.autoscale();ax.set_aspect("equal")
    for (name,row),v,nhit in zip(layout.iterrows(),values,hits):
        label=name.replace("ADC","").replace("-IN","/")
        ax.text(row.x_mm,row.y_mm,label+"\n"+str(nhit),ha="center",va="center",fontsize=6.6,
                color="white" if nhit and c.norm(v)>.6 else "#14212a")
    fig.colorbar(c,ax=ax,shrink=.72,label="Events with nuclear-gamma charge on pad (%)")
    ax.set(xlabel="x (mm)",ylabel="y (mm)")
    fig.suptitle("Where nuclear gamma rays produce collected charge",x=.09,ha="left",fontsize=17,weight="bold")
    cond="alpha entries" if sample=="tagged" else "unconditional source decays"
    ax.set_title(f"{SOURCE[source]} · {field} V/cm · {n:,} {cond}\nPad label = ADC/input and hit count. Grey = zero observed.",fontsize=10)
    pdf.savefig(fig);plt.close(fig)


def spectrum_page(pdf,energies,source,field):
    fig,axes=plt.subplots(2,1,figsize=(10.6,7.8),layout="constrained")
    fig.suptitle(f"Central 25-pad energy   ·   {SOURCE[source]}   ·   {field} V/cm",fontsize=15)
    for ax,edges,sub in [(axes[0],np.arange(0,5800+10,10),"Full spectrum"),(axes[1],np.arange(5130,5620+2,2),"Alpha peak region")]:
        for (name,s),color,style in zip(energies.items(),["#444f5c","#0072b2","#cc580c"],[":","-","--"]):
            c,_=np.histogram(s,edges)
            ax.stairs(c/len(s)/np.diff(edges),edges,label=name,color=color,ls=style,linewidth=1.5)
        ax.set(title=sub,xlabel="Reconstructed energy (keV)",ylabel="Probability / keV",xlim=(edges[0],edges[-1]))
        if ax==axes[0]: ax.set_yscale("log")
        ax.legend(fontsize=9)
        ax.grid(axis="y",alpha=.2)
    pdf.savefig(fig);plt.close(fig)


def main(root, old, out):
    out.mkdir(parents=True,exist_ok=True)
    layout=ordered_layout()
    padrows=[]; rates=[]; spectra=[]; differences=[]
    with PdfPages(out/"gamma-pad-maps.pdf") as maps,PdfPages(out/"red25-spectra.pdf") as spec:
        for source in SOURCE:
            with PdfPages(out/f"violins-{source}.pdf") as violins:
                for field in FIELDS:
                    for sample in ("tagged","unconditional"):
                        q,prim,n,ids=read_sample(root,sample,source,field,layout)
                        gamma=q[:,1]
                        hits=(gamma>0).sum(axis=0)
                        anyhit=gamma.sum(axis=1)>0
                        rates.append([sample,source,field,n,int(anyhit.sum()),int((gamma[:,layout.red_frame].sum(axis=1)>0).sum())])
                        padrows.extend([sample,source,field,ch,n,h,100*h/n,gamma[:,i].sum()/n] for i,(ch,h) in enumerate(zip(layout.index,hits)))
                        gamma_map(maps,layout,hits,n,source,field,sample)
                        if sample=="unconditional":
                            continue
                        assert len(ids)==n==10000
                        red=layout.red_frame.to_numpy();total=q.sum(axis=1);others=q[:,1:].sum(axis=1)
                        for arr,title in zip([total,q[:,0],others,gamma],COMPONENT):
                            unit=20000 if title in COMPONENT[:2] else 500
                            ymax=unit*(1+int(arr[:,layout.readable].max())//unit)
                            violin(violins,arr,layout,source,field,title,prim.sum(axis=1),ymax)
                        branch = pd.read_csv(root/sample/source/"events.csv").set_index("event_id").loc[ids,"alpha_birth_keV"].round().to_numpy()
                        for line in (5486,5443,5388):
                            keep = branch == line
                            arr = q[keep,0]
                            violin(violins,arr,layout,source,field,f"Alpha family · {line} keV branch",
                                   prim[keep].sum(axis=1),20000*(1+int(arr[:,layout.readable].max())//20000))
                        slug="assembly" if source=="assembly" else "exit_5486"
                        with np.load(old/"pads"/slug/f"Ne-0.8bar-{field}Vcm.npz") as z:
                            mono=z["pad_counts"][:,z["red25"]].sum(axis=1)*W/1000
                        alpha=q[:,0,red].sum(axis=1)*W/1000
                        full=total[:,red].sum(axis=1)*W/1000
                        assert np.all(full>=alpha) and len(mono)==n
                        energies={"5.486 MeV mono-alpha":mono,"Am-241 alpha family":alpha,"Am-241 all products":full}
                        spectrum_page(spec,energies,source,field)
                        bins=np.arange(0,6000+2,2)
                        for label,e in energies.items():
                            c,_=np.histogram(e,bins);assert c.sum()==n
                            spectra.extend([source,field,label,lo,h] for lo,h in zip(bins[:-1],c))
                        extra=full-alpha
                        differences.append([source,field,n,(extra>0).sum(),extra.mean(),extra.max()])
    for file,rows,cols in [
        ("gamma-pads",padrows,"sample source field_V_cm channel denominator hit_events hit_percent mean_e"),
        ("gamma-rates",rates,"sample source field_V_cm denominator any_bonded_hit red25_hit"),
        ("red25-spectra",spectra,"source field_V_cm component low_keV count_per_2keV"),
        ("red25-extra",differences,"source field_V_cm events extra_hit_events mean_extra_keV max_extra_keV")]:
        table = pd.DataFrame(rows,columns=cols.split())
        if file == "gamma-pads":
            from scipy.stats import beta
            k,n = table.hit_events,table.denominator
            table["hit_pct_low95"] = np.where(k>0,100*beta.ppf(.025,k,n-k+1),0)
            table["hit_pct_high95"] = np.where(k<n,100*beta.ppf(.975,k+1,n-k),100)
        table.to_csv(out/(file+".csv"),index=False)


if __name__=="__main__":
    app=argparse.ArgumentParser(description=__doc__)
    for key in ("root","old","out"): app.add_argument(key,type=Path)
    main(**vars(app.parse_args()))
