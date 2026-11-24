"""Fit the assembly envelope and resolved exit peaks to integrated 2-keV bin counts."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pandas as pd
from scipy.optimize import brentq, least_squares, minimize_scalar
from scipy.special import ndtr, xlogy
from scipy.stats import chi2, norm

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


# Three dominant lines in the campaign's Geant4 RDM 6.1.2 alpha-branches.csv.
LINE_KEV = np.array([5485.5914, 5442.8954, 5388.2809])
BRANCH = np.array([84.606, 13.070, 1.6562])
NOMINAL_EFF_FACTOR = 1.25
NOMINAL_SPACING_SIGMA = 2.0


def triplet_fit(data, field, eff_factor, spacing_sigma, limits=(5260, 5460)):
    bins = data[(data.low_keV >= limits[0]) & (data.low_keV < limits[1])].sort_values("low_keV")
    lo = bins.low_keV.to_numpy()[:, None]
    counts = bins.count_per_2keV.to_numpy()
    assert np.all(np.diff(lo[:, 0]) == 2)

    def unpack(v):
        main_area, main_mu, sigma, log_eff2, log_eff3, shift2, shift3, bg = v
        areas = main_area * BRANCH / BRANCH[0] * np.exp([0, log_eff2, log_eff3])
        mus = main_mu + (LINE_KEV - LINE_KEV[0]) + np.array([0, shift2, shift3])
        return areas, mus, sigma, bg

    def expected_counts(v):
        areas, mus, sigma, bg = unpack(v)
        means = (ndtr((lo + 2 - mus)/sigma) - ndtr((lo - mus)/sigma)) @ areas + 2*bg
        return np.maximum(means, 1e-12)

    def residual(v, counts):
        means = expected_counts(v)
        dev = 2 * (means - counts + xlogy(counts, counts/means))
        data_resid = np.sign(counts - means) * np.sqrt(np.maximum(dev, 0))
        pulls = np.r_[v[3:5]/np.log(eff_factor), v[5:7]/spacing_sigma]
        return np.r_[data_resid, pulls]

    initial = [8200, 5400, 19, 0, 0, 0, 0, 1]
    def solve(observed, start):
        result = least_squares(residual, start, args=(observed,), x_scale="jac",
                               bounds=([1, 5360, 1, -15, -15, -20, -20, 0],
                                       [20000, 5440, 65, 5, 5, 20, 20, 150]),
                               ftol=1e-10, xtol=1e-10)
        if not result.success:
            raise RuntimeError(result.message)
        return result

    result = solve(counts, initial)
    def widths(v):
        areas, mus, sigma, _ = unpack(v)
        def signal(x):
            return np.sum(areas * np.exp(-.5*((x-mus)/sigma)**2), axis=-1)
        peak = minimize_scalar(lambda x: -signal(x), bounds=(mus[0]-sigma, mus[0]+sigma),
                               method="bounded").x
        half = signal(peak)/2
        # Keep the connected half-height interval containing the global main peak.
        coord = np.linspace(mus[-1]-8*sigma, mus[0]+8*sigma, 1200)
        height = signal(coord[:, None])
        assert signal(peak) >= height.max() * (1-1e-6)
        crossings = np.flatnonzero(np.diff(np.sign(height-half)))
        roots = [brentq(lambda x: signal(x)-half, coord[i], coord[i+1]) for i in crossings]
        width = min(x for x in roots if x>peak) - max(x for x in roots if x<peak)
        return peak, width

    areas, mus, sigma, bg = unpack(result.x)
    peak, width = widths(result.x)
    deviance = sum(result.fun[:-4]**2)
    row = dict(field_V_cm=field, lo_keV=limits[0], hi_keV=limits[1], eff_factor=eff_factor,
               spacing_sigma_keV=spacing_sigma, main_mu=mus[0], sigma_keV=sigma,
               single_fwhm_keV=2*FACTOR*sigma, single_R_pct=200*FACTOR*sigma/mus[0],
               composite_peak_keV=peak, composite_fwhm_keV=width, composite_R_pct=100*width/peak,
               baseline_per_keV=bg, spectrum_deviance=deviance, n_bins=len(counts),
               n_parameters=8, penalty=sum(result.fun[-4:]**2))
    for line, area, mu in zip((5486, 5443, 5388), areas, mus):
        row[f"area_{line}"] = area
        row[f"mu_{line}"] = mu
    row["rel_eff_5443"], row["rel_eff_5388"] = np.exp(result.x[3:5])
    if (eff_factor, spacing_sigma, limits) == (NOMINAL_EFF_FACTOR, NOMINAL_SPACING_SIGMA, (5260, 5460)):
        # Conditional on this response model and these fixed regularization settings.
        rng = np.random.default_rng(241000 + int(field))
        means = expected_counts(result.x)
        toys = []
        for _ in range(499):
            replica = solve(rng.poisson(means), result.x)
            toy_peak, toy_width = widths(replica.x)
            toys.append((sum(replica.fun[:-4]**2), 100*toy_width/toy_peak))
        toy_dev, toy_R = np.transpose(toys)
        row.update(n_toys=len(toys), gof_exceed=int(sum(toy_dev >= deviance)),
                   gof_p=(1 + sum(toy_dev >= deviance))/(len(toys)+1),
                   composite_R_stat_pct=np.std(toy_R, ddof=1))
    return row


def triplet_panel(fig, grid, peakax, note, data, r):
    subgrid = grid[1, 0].subgridspec(2, 1, height_ratios=(3, 1), hspace=.08)
    peakax.set_subplotspec(subgrid[0])
    residual_ax = fig.add_subplot(subgrid[1], sharex=peakax)
    peakax.tick_params(labelbottom=False)
    peakax.set_xlabel("")
    bins = data[(data.component == FULL) & (data.low_keV >= r.lo_keV) &
                (data.low_keV < r.hi_keV)].sort_values("low_keV")
    edges = bins.low_keV.to_numpy()
    x = np.linspace(r.lo_keV, r.hi_keV, 700)
    model = np.full_like(x, r.baseline_per_keV)
    expected = np.full(len(edges), 2*r.baseline_per_keV)
    for line, color, style in zip((5486,5443,5388), ("#844369","#1d907f","#b88328"), ("--","-.",":")):
        area, mu = r[f"area_{line}"], r[f"mu_{line}"]
        curve = area*norm.pdf(x, mu, r.sigma_keV)
        model += curve
        expected += area*(ndtr((edges+2-mu)/r.sigma_keV) - ndtr((edges-mu)/r.sigma_keV))
        peakax.plot(x, curve/10000, color=color, ls=style, lw=1.15, label=f"{line} keV")
    peakax.plot(x, model/10000, color="#633597", lw=1.8, label="Sum + background")
    peakax.set_xlim(r.lo_keV-5, r.hi_keV+5)
    peakax.legend(fontsize=8, ncol=2, loc="upper left")
    residual_ax.axhline(0, color=".45", lw=.8)
    residual_ax.scatter(edges+1, (bins.count_per_2keV-expected)/np.sqrt(expected), s=7,
                        color="#633597")
    residual_ax.set(xlabel="Reconstructed energy (keV)", ylabel="Pull")
    note.text(0,.98,"Am-241 · all products",size=13,weight="bold",va="top")
    lines = [
        "Three Gaussian lines + flat background",
        f"Shared line FWHM   {r.single_fwhm_keV:.1f} keV ({r.single_R_pct:.3f}%)",
        f"Composite FWHM    {r.composite_fwhm_keV:.1f} keV ({r.composite_R_pct:.3f}%)",
        f"Fitted relative yields / branching ratios",
        f"5486 : 5443 : 5388     1 : {r.rel_eff_5443:.2f} : {r.rel_eff_5388:.2f}",
        "Efficiency ratio prior: ×/÷ 1.25 (1σ)",
        "Spacing prior: 2 keV (1σ)",
        f"Deviance {r.spectrum_deviance:.1f} · toy p = {r.gof_p:.3f}",
        "Pull = (observed − fitted) / √fitted",
    ]
    for i, line in enumerate(lines):
        note.text(0,.83-i*.09,line,fontsize=9.4)


def plot_page(pdf,data,fits,source,field,triplet=None):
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
    if source=="assembly":
        triplet_panel(fig,grid,peakax,note,data,triplet)
    else:
        for r in chosen.itertuples():
            x=np.linspace(r.lo_keV,r.hi_keV,500)
            sig=np.where(x<r.mode_keV,r.sigma_left,r.sigma_right)
            curve=r.baseline_per_keV + r.area*np.sqrt(2/np.pi)/(r.sigma_left+r.sigma_right)*np.exp(-.5*((x-r.mode_keV)/sig)**2)
            peakax.plot(x,curve/10000,color="#633597",lw=1.75)
        peakax.plot([],[],color="#633597",label="Fit to all products")
        peakax.legend(fontsize=9,loc="upper left")
        note.text(0,.98,"Am-241 · all products",size=13,weight="bold",va="top")
        note.text(0,.87,"FWHM / fitted peak  ±  1 stat. σ",size=10)
        for i,r in enumerate(chosen.itertuples()):
            y=.70-i*.21
            note.text(0,y,f"{r.peak} keV line",fontsize=10,color="#444")
            note.text(0,y-.09,f"{r.R_pct:.3f} ± {r.stat_pct:.3f}%   ({r.FWHM_keV:.1f} keV)",fontsize=11)
        note.text(0,.07,"Local Gaussian + flat background",fontsize=9)
    for ax in (overview,peakax): ax.grid(axis="y",alpha=.18)
    pdf.savefig(fig);plt.close(fig)


def render(data,output):
    fits=fit_all(data)
    output.mkdir(parents=True,exist_ok=True)
    fits.to_csv(output/"red25-fits.csv",index=False)
    rows = []
    assembly = data[(data.source == "assembly") & (data.component == FULL)]
    for field, spectrum in assembly.groupby("field_V_cm"):
        for factor in (1.10, NOMINAL_EFF_FACTOR, 1.50, np.inf):
            rows.append(triplet_fit(spectrum, field, factor, NOMINAL_SPACING_SIGMA))
        for spacing in (1., 5.):
            rows.append(triplet_fit(spectrum, field, NOMINAL_EFF_FACTOR, spacing))
        for window in ((5268,5452), (5252,5468)):
            rows.append(triplet_fit(spectrum, field, NOMINAL_EFF_FACTOR, NOMINAL_SPACING_SIGMA, window))
    triplets = pd.DataFrame(rows)
    triplets.to_csv(output/"red25-triplet-fits.csv",index=False)
    nominal = triplets[(triplets.eff_factor==NOMINAL_EFF_FACTOR) &
                       (triplets.spacing_sigma_keV==NOMINAL_SPACING_SIGMA) &
                       (triplets.lo_keV==5260)].set_index("field_V_cm")
    with PdfPages(output/"red25-spectra.pdf") as pdf:
        for (source,field),g in data.groupby(["source","field_V_cm"]):
            plot_page(pdf,g,fits[(fits.source==source)&(fits.field_V_cm==field)],source,field,nominal.loc[field] if source=="assembly" else None)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    render(pd.read_csv(args.csv),args.output)
