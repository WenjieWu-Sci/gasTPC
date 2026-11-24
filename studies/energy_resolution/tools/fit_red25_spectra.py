"""Fit the assembly envelope and resolved exit peaks to integrated 2-keV bin counts."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.special import ndtr
from scipy.stats import chi2

FACTOR = np.sqrt(2*np.log(2))
FULL = "Am-241 all products"
MONO = "5.486 MeV mono-alpha"
FAMILY = "Am-241 alpha family"
VIEWS = (MONO, FAMILY, FULL)
COLORS = ("#4c5967","#0869a5","#c35415")


def split_cdf(x, mode, left, right):
    t = x-mode
    return np.where(t<0, 2*left*ndtr(t/left)/(left+right),
                    (left+right*(2*ndtr(t/right)-1))/(left+right))


def fit(lo, counts, limits, model):
    a,b=limits
    take=(lo>=a)&(lo<b)
    x,y=lo[take],counts[take]
    peak=x[np.argmax(y)]+1
    asymmetric=model=="split Gaussian"
    # Flat underlying density in counts per keV. Positive amplitudes and widths.
    def params(v):
        return (v[0],v[1],v[2],v[3] if asymmetric else v[2],v[-1])
    def predict(v):
        n,m,l,r,c=params(v)
        return n*(split_cdf(x+2,m,l,r)-split_cdf(x,m,l,r))+2*c
    def residual(v):
        mu=np.maximum(predict(v),1e-12)
        dev=2*(mu-y+y*np.log(np.maximum(y,1)/mu))
        return np.sign(y-mu)*np.sqrt(np.maximum(dev,0))
    init=[float(y.sum()),peak,10]+([10] if asymmetric else [])+[.5]
    low=[1.,a,1.]+([1.] if asymmetric else [])+[0.]
    high=[1e6,b,b-a]+([b-a] if asymmetric else [])+[1e4]
    opt=least_squares(residual,init,bounds=(low,high),x_scale="jac",ftol=1e-10,xtol=1e-10)
    if not opt.success: raise RuntimeError(opt.message)
    n,m,l,r,c=params(opt.x)
    width=FACTOR*(l+r)
    # Inverse Poisson information; account for width/peak covariance.
    jac=np.empty((len(x),len(opt.x)))
    for i,value in enumerate(opt.x):
        step=1.e-5*max(1.,abs(value))
        delta=np.zeros_like(opt.x)
        delta[i]=step
        jac[:,i]=(predict(opt.x+delta)-predict(opt.x-delta))/(2*step)
    info=jac.T @ (jac/np.maximum(predict(opt.x),1.e-12)[:,None])
    cov=np.linalg.inv(info)
    grad=np.zeros(len(opt.x))
    grad[1]=-100*width/m**2
    grad[2]=100*FACTOR/m*(1 if asymmetric else 2)
    if asymmetric: grad[3]=100*FACTOR/m
    D=np.sum(residual(opt.x)**2); dof=len(y)-len(opt.x)
    return dict(model=model,lo_keV=a,hi_keV=b,area=n,mode_keV=m,sigma_left=l,sigma_right=r,
                baseline_per_keV=c,FWHM_keV=width,R_pct=100*width/m,stat_pct=np.sqrt(grad@cov@grad),
                deviance=D,ndf=dof,p_value=chi2.sf(D,dof),AIC=D+2*len(opt.x))


def fit_all(df):
    rows=[]
    for (source,field,view),g in df.groupby(["source","field_V_cm","component"]):
        if source=="assembly":
            windows=[("envelope",(5340,5450),("Gaussian","split Gaussian"))]
        else:
            windows=[("5486",(5466,5504),("Gaussian",))]
            if view!=MONO:
                windows.extend([("5443",(5424,5460),("Gaussian",)),("5388",(5372,5404),("Gaussian",))])
        for peak,(a,b),models in windows:
            for model in models:
                for shift in (-4,0,4):
                    res=fit(g.low_keV.to_numpy(),g.count_per_2keV.to_numpy(),(a-shift,b+shift),model)
                    rows.append(dict(source=source,field_V_cm=field,component=view,peak=peak,window_shift_keV=shift,**res))
    return pd.DataFrame(rows)


def plot_page(pdf,data,fits,source,field):
    fig=plt.figure(figsize=(12.2,8.1))
    grid=fig.add_gridspec(2,2,width_ratios=[2.35,1],height_ratios=[.8,1.3],
                          left=.075,right=.975,bottom=.09,top=.89,hspace=.42,wspace=.12)
    overview=fig.add_subplot(grid[0,:])
    peakax=fig.add_subplot(grid[1,0])
    note=fig.add_subplot(grid[1,1]);note.axis("off")
    name="Actual source assembly" if source=="assembly" else "Branch-energy bore exit"
    fig.suptitle(f"Central 25-pad energy  ·  {name}  ·  {field} V/cm",y=.97,fontsize=17)
    for label,color,style in zip(VIEWS,COLORS,[":","-","--"]):
        g=data[data.component==label].sort_values("low_keV")
        lo=g.low_keV.to_numpy(); count=g.count_per_2keV.to_numpy()
        assert count.sum()==10000 and np.all(np.diff(lo)==2)
        overview.stairs(count.reshape(-1,5).sum(1)/100000,np.r_[lo[::5],lo[-1]+2],
                        label=label,ls=style,color=color)
        peakax.stairs(count/20000,np.r_[lo,lo[-1]+2],ls=style,color=color,alpha=.76)
    overview.set(xlim=(0,5800),yscale="log",ylabel="Probability / keV",xlabel="Reconstructed energy (keV)")
    overview.legend(loc="upper left",ncol=3,fontsize=9)
    nominal=fits[(fits.component==FULL)&(fits.window_shift_keV==0)]
    chosen=nominal[nominal.model==("Gaussian" if source=="exit" else "split Gaussian")].sort_values("mode_keV",ascending=False)
    peakax.set(xlim=(5310,5525) if source=="exit" else (5300,5480),ylim=(0,None),
               xlabel="Reconstructed energy (keV)",ylabel="Probability / keV")
    for r in chosen.itertuples():
        x=np.linspace(r.lo_keV,r.hi_keV,500)
        sig=np.where(x<r.mode_keV,r.sigma_left,r.sigma_right)
        curve=r.baseline_per_keV + r.area*np.sqrt(2/np.pi)/(r.sigma_left+r.sigma_right)*np.exp(-.5*((x-r.mode_keV)/sig)**2)
        peakax.plot(x,curve/10000,color="#633597",lw=1.75)
    peakax.plot([],[],color="#633597",label="Fit to all products")
    peakax.legend(fontsize=9,loc="upper left")
    note.text(0,.98,"Am-241 · all products",size=13,weight="bold",va="top")
    note.text(0,.87,"FWHM / fitted peak  ±  1 stat. σ",size=10)
    if source=="exit":
        for i,r in enumerate(chosen.itertuples()):
            y=.70-i*.21
            note.text(0,y,f"{r.peak} keV line",fontsize=10,color="#444")
            note.text(0,y-.09,f"{r.R_pct:.3f} ± {r.stat_pct:.3f}%   ({r.FWHM_keV:.1f} keV)",fontsize=11)
        note.text(0,.07,"Local Gaussian + flat background",fontsize=9)
    else:
        r=chosen.iloc[0]
        note.text(0,.69,"Composite peak",fontsize=11)
        note.text(0,.56,f"{r.R_pct:.3f} ± {r.stat_pct:.3f}%",fontsize=18,weight="bold",color="#633597")
        note.text(0,.43,f"FWHM {r.FWHM_keV:.1f} keV   ·   mode {r.mode_keV:.1f} keV",size=10)
        note.text(0,.27,"Split Gaussian + flat background",size=10)
        note.text(0,.16,f"Fit window {r.lo_keV:.0f}–{r.hi_keV:.0f} keV",size=10)
    for ax in (overview,peakax): ax.grid(axis="y",alpha=.18)
    pdf.savefig(fig);plt.close(fig)


def render(data,output):
    fits=fit_all(data)
    output.mkdir(parents=True,exist_ok=True)
    fits.to_csv(output/"red25-fits.csv",index=False)
    with PdfPages(output/"red25-spectra.pdf") as pdf:
        for (source,field),g in data.groupby(["source","field_V_cm"]):
            plot_page(pdf,g,fits[(fits.source==source)&(fits.field_V_cm==field)],source,field)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    render(pd.read_csv(args.csv),args.output)
