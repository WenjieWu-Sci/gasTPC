"""Compare SeF6 peak widths by topology and between mono- and two-electron sources."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kstest, spearmanr

from studies.energy_resolution.spectrum_width import BinnedSpectrum, exact_width
from studies.energy_resolution.pilot_response import sha256

Q = 2997.9
VARS = {"angle": "Opening angle (deg)", "r2": "Vertex radius squared / R²",
        "drift": "Vertex drift distance (cm)", "M": "Selected channels"}


def load_events(directory, num_electrons):
    pairs = pd.read_csv(directory/"paired.csv").rename(columns={"event_id":"eventID"})
    assert not pairs.duplicated(["batch","eventID"]).any() and set(pairs.status)=={"OK"}
    columns = ["x0_mm","y0_mm","z0_mm"]
    axes = ["dir_x","dir_y","dir_z"]
    events = []
    for batch in sorted(directory.glob("batch-*")):
        bid = int(batch.name.split("-")[1])
        prim = pd.read_csv(batch/"deposit_primaries.csv")
        e = prim[prim.primary_index==0].set_index("eventID").copy()
        assert len(prim)==len(e)*num_electrons and set(prim.pdg)=={11}
        assert e.index.is_unique
        e["T1"] = e.kinetic_keV
        if num_electrons==2:
            p2 = prim[prim.primary_index==1].set_index("eventID").reindex(e.index)
            assert np.array_equal(e[columns],p2[columns])
            v1, v2 = (t[axes].to_numpy() for t in (e,p2))
            cosine = np.sum(v1*v2,axis=1)/(np.linalg.norm(v1,axis=1)*np.linalg.norm(v2,axis=1))
            e["angle"] = np.degrees(np.arccos(cosine.clip(-1,1)))
            e["T2"] = p2.kinetic_keV
            assert np.max(abs(e.T1+e.T2-Q)) < .02
        else:
            assert np.max(abs(e.T1-Q))<.02
        e["r2"] = (e.x0_mm**2+e.y0_mm**2)/445**2
        e["drift"] = (800-e.z0_mm)/10
        assert e.r2.between(0,1).all() and e.drift.between(0,160).all()
        steps = pd.read_csv(batch/"deposit_steps.csv",usecols=["eventID","trackID","pdg","x_mm","y_mm","z_mm"])
        steps = steps[(steps.pdg==11)&steps.trackID.between(1,num_electrons)]
        origin = e.loc[steps.eventID,columns].to_numpy()
        dx = steps[["x_mm","y_mm","z_mm"]].to_numpy()-origin
        steps["reach"] = np.linalg.norm(dx,axis=1)
        e["reach"] = steps.groupby("eventID").reach.max()
        e["batch"] = bid
        events.append(e.reset_index())
    all_events = pd.concat(events,ignore_index=True)
    selected = pairs.merge(all_events,on=["batch","eventID"],validate="one_to_one")
    assert len(selected)==len(pairs) and selected.reach.notna().all()
    return all_events,selected


def energy(sample,enc):
    return .032*(sample.qhat0.to_numpy()+enc*sample.noise_sum.to_numpy()/70)


def width(sample,enc,trials,rng):
    x = energy(sample,enc)
    value = exact_width(x)["dominant_R_pct"]
    assert value is not None
    spec = BinnedSpectrum(x)
    boot = np.array([spec.evaluate(np.bincount(rng.integers(len(x),size=len(x)),minlength=len(x)))[0]
                     for _ in range(trials)])
    assert np.isfinite(boot).mean()>.98
    # Delta-method standard error for 2.355 * sample SD / sample mean.
    mu, sd = x.mean(), x.std()
    u = x - mu
    influence = 235.482*((u*u-sd*sd)/(2*sd*mu) - sd*u/(mu*mu))
    return dict(gaussian_se=float(influence.std()/np.sqrt(len(x))),value=value,ci=np.nanpercentile(boot,[2.5,97.5]).tolist(),n=len(x),
                mean_M=sample.M.mean(),gaussian=235.482*x.std(ddof=1)/x.mean()),boot


def adjusted_variance(sample,enc):
    # Linear projection of squared residual on standardized covariates. HC3 robust covariance.
    X=sample[list(VARS)].to_numpy()
    X=(X-X.mean(0))/X.std(0)
    X=np.column_stack([np.ones(len(X)),X])
    e=energy(sample,enc)
    y=(e-e.mean())**2
    inv=np.linalg.inv(X.T@X)
    beta=inv@X.T@y
    h=np.einsum("ij,jk,ik->i",X,inv,X)
    scores=X*((y-X@beta)/(1-h))[:,None]
    se=np.sqrt(np.diag(inv@(scores.T@scores)@inv))
    return {v:[float(b),float(b-1.96*s),float(b+1.96*s)] for v,b,s in zip(VARS,beta[1:],se[1:])}


def analyze(two,one,out,trials):
    from studies.energy_resolution.tools.sef6_topology_plot import distributions, widths_plot
    out.mkdir(parents=True,exist_ok=True)
    a,s=load_events(two,2)
    b,t=load_events(one,1)
    assert len(s)==len(t)
    rng=np.random.default_rng(821609)
    data={"paired_sha256":{"one":sha256(one/"paired.csv"),"two":sha256(two/"paired.csv")}}
    for name,generated,accepted in [("two",a,s),("one",b,t)]:
        data[name]=dict(generated=len(generated),selected=len(accepted),mean_M=accepted.M.mean(),
                        median_M=accepted.M.median(),median_reach=accepted.reach.median(),
                        mean_reach=accepted.reach.mean(),source_uniform_ks_p=[
                            kstest(generated.r2,"uniform").pvalue,kstest(generated.drift/160,"uniform").pvalue,
                            kstest((generated.dir_z+1)/2,"uniform").pvalue],
                        edep_min=accepted.edep_keV.min(),edep_max=accepted.edep_keV.max())
    data["source"]=dict(mean_angle=a.angle.mean(),mean_T1=a.T1.mean(),mean_T2=a.T2.mean(),
                        selected_angle=s.angle.mean(),T1_T2_mean_sum=float((a.T1+a.T2).mean()))
    data["inclusive"]={}
    for enc in (0,30,75,80,90):
        d,db=width(s,enc,trials,rng)
        m,mb=width(t,enc,trials,rng)
        rms_delta=m["gaussian"]-d["gaussian"]
        rms_se=np.hypot(m["gaussian_se"],d["gaussian_se"])
        data["inclusive"][enc]=dict(two=d,one=m,gaussian_delta=rms_delta,
                                   gaussian_delta_ci=[rms_delta-1.96*rms_se,rms_delta+1.96*rms_se],
                                   delta=m["value"]-d["value"],
                                   delta_ci=np.nanpercentile(mb-db,[2.5,97.5]).tolist())
    data["quartiles"]={}
    for var in VARS:
        cuts=np.quantile(s[var],[.25,.5,.75])
        grp=np.searchsorted(cuts,s[var],side="left")
        rows=[]
        for i in range(4):
            sub=s[grp==i]
            row=dict(x=sub[var].mean(),lo=sub[var].min(),hi=sub[var].max(),n=len(sub),
                     M=sub.M.mean())
            for enc in [30,75]:
                row[enc]=width(sub,enc,trials//2,rng)[0]
            rows.append(row)
        data["quartiles"][var]=rows
    data["variance_HC3"]={e:adjusted_variance(s,e) for e in (0,30,75)}
    data["corr_M"]={v:spearmanr(s.M,s[v]).statistic for v in ("angle","r2","drift","reach")}
    data["acceptance_by_r2_half"]=[len(s[s.r2.between(i,i+.5)])/len(a[a.r2.between(i,i+.5)]) for i in [0,.5]]
    data["trials_per_inclusive"]=trials
    (out/"sef6-topology.json").write_text(json.dumps(data,indent=2,default=lambda v:v.item())+"\n")
    distributions(a,s,t,out)
    widths_plot(data,out)
    print(json.dumps({k:data[k] for k in ("two","one","corr_M","variance_HC3")},default=lambda v:v.item()),flush=True)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    for arg in ("two","one","output"):
        cli.add_argument(arg,type=Path)
    cli.add_argument("--trials",type=int,default=2000)
    opts=cli.parse_args()
    analyze(opts.two,opts.one,opts.output,opts.trials)
