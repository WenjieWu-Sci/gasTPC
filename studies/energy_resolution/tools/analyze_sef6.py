"""Audit Se-82 deposits, measure paired peak widths and separate variance contributions."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import kstest
from studies.energy_resolution.spectrum_width import BinnedSpectrum, exact_width
from studies.energy_resolution.pilot_response import assign_cells, load_layout, sha256
from studies.energy_resolution.tools.collect_sef6 import ACTIVE_RADIUS_MM, CONFIG, READOUT_DIAMETER_MM, Q

GRID = np.array([0,10,20,30,40,50,60,65,70,75,80,85,90,95,100,110,120,140,160])
W = .032
R = 235.4820045

def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))

def crossing(widths):
    for i, (lo, hi) in enumerate(zip(widths[:-1],widths[1:])):
        if not np.isfinite(lo+hi):
            return np.nan
        if lo < 1 <= hi:
            return GRID[i] + (1-lo)/(hi-lo)*(GRID[i+1]-GRID[i])
    return np.nan

def run(directory):
    reference = json.loads((directory/"reference.json").read_text())
    layout = json.loads((directory/"readout-summary.json").read_text())
    assert reference["layout_sha256"] == layout["layout_sha256"] == sha256(directory/"readout-layout.json")
    assert reference["mask_sha256"] == layout["readable_mask_sha256"]
    assert layout["summary"]["diameter_mm"] == READOUT_DIAMETER_MM
    polygons = load_layout(directory/"readout-layout.json", CONFIG/"readable_mask_sef6_900_all.json")
    azimuth = 2*np.pi*np.arange(360)/360
    unit = np.column_stack([np.cos(azimuth), np.sin(azimuth)])
    boundary_checks = {}
    for radius in (445., 447.5, 449.99, 450.01):
        assigned = assign_cells(radius*unit, polygons)
        inside = int(np.count_nonzero(assigned >= 0))
        assert inside == (360 if radius < READOUT_DIAMETER_MM/2 else 0)
        boundary_checks[str(radius)] = dict(assigned=inside, probes=360)
    selected = []
    source = []
    ids = set()
    seeds = set()
    raw_batches = set()
    unavailable = full = generated = 0
    for b in sorted(directory.glob("batch-*")):
        assert b.resolve() not in raw_batches
        raw_batches.add(b.resolve())
        manifest = json.loads((b/"manifest.json").read_text())
        batch = int(b.name.split("-")[1])
        assert manifest["status"]=="COMPLETE"
        config = manifest["config"]
        assert config["random_seed"] == 41000000+batch and config["ionization_seed"] == 42000000+batch
        assert sha256(b/"config.json") == manifest["config_sha256"]
        assert json.loads((b/"config.json").read_text()) == config
        assert config["tpc_radius_cm"]*10 == ACTIVE_RADIUS_MM
        assert abs(config["tpc_length_cm"]-config["anode_thickness_cm"]-config["cathode_thickness_cm"]-160)<1e-8
        assert all(sha256(b/name)==h for name,h in manifest["output_sha256"].items())
        for seed in [manifest["config"]["random_seed"],manifest["config"]["ionization_seed"],
                     43000000+batch,44000000+batch]:
            assert seed not in seeds
            seeds.add(seed)
        events = rows(b/"deposit_events.csv")
        prim = rows(b/"deposit_primaries.csv")
        cand = rows(b/"deposit_bb_candidates.csv")
        assert len(prim)==2*len(events)==2*len(cand)
        generated += len(events)
        rejected_charge = set()
        logged_rejections = {int(line.split("event=")[1]) for line in
                             (b/"stderr.log").read_text().splitlines()
                             if line.startswith("[EventAction] ionization_out_of_domain event=")}
        truth = []
        for i,(e,c) in enumerate(zip(events,cand)):
            pair = prim[2*i:2*i+2]
            assert int(e["eventID"])==int(c["event_id"])==i and c["accepted"]=="1"
            assert all(int(r["eventID"])==i and r["pdg"]=="11" for r in pair)
            assert abs(sum(float(r["kinetic_keV"]) for r in pair)-Q)<.02
            pos = [[float(r[k]) for k in ("x0_mm","y0_mm","z0_mm")] for r in pair]
            assert pos[0]==pos[1]
            x,y,z = pos[0]
            r2=(x*x+y*y)/ACTIVE_RADIUS_MM**2
            assert 0<=r2<=1.000003 and abs(z)<=800.001
            directions = np.array([[float(r[k]) for k in ("dir_x","dir_y","dir_z")] for r in pair])
            u=float(c["u"])
            assert abs(directions[0]@directions[1]-u)<4e-6
            vertex=tuple(pos[0])+tuple(directions[0])
            assert vertex not in ids
            ids.add(vertex)
            source.append([r2,(z+800)/1600,directions[0,2],directions[1,2],u])
            is_full=abs(float(e["edep_total_keV"])-Q)<=.001*Q
            if int(e["n_e_primary_total"])<0:
                assert not is_full and int(e["n_e_surviving_total"])==-1
                rejected_charge.add(i)
                unavailable += 1
            if is_full: truth.append(i)
        assert rejected_charge == logged_rejections
        response=rows(b/"response.csv")
        assert truth==[int(r["event_id"]) for r in response]
        full+=len(truth)
        for r in response:
            assert int(r["conservation_error"])==0 and int(r["attachment"])==0
            if r["status"]=="OK":
                assert int(r["primary"])-sum(int(r[k]) for k in ("outside","unreadable","unselected_readable"))==float(r["qhat0"])
                selected.append(dict(batch=batch,**r))
    assert len(selected) == reference.get("target_selected",1000)
    assert len({(r["batch"],r["event_id"]) for r in selected}) == len(selected)
    reused = reference.get("reused")
    if reused:
        original = Path(reused["path"])/"paired.csv"
        assert sha256(original) == reused["paired_sha256"]
        normalized = [{k:str(v) for k,v in r.items()} for r in selected[:reused["selected"]]]
        assert normalized == rows(original)
    with (directory/"paired.csv").open("w") as f:
        writer=csv.DictWriter(f,fieldnames=list(selected[0]))
        writer.writeheader()
        writer.writerows(selected)
    def arr(k): return np.array([float(r[k]) for r in selected])
    m,base,z = arr("M"),W*arr("qhat0"),W*arr("noise_sum")/70
    parts = np.array([arr("edep_keV")-Q,-arr("niel_keV"),W*arr("primary")-arr("eion_keV"),
                      W*(arr("qhat0")-arr("primary")), z])
    assert np.allclose(parts[:4].sum(axis=0)+Q,base,atol=2e-5,rtol=0)
    cov = np.cov(parts)
    cdr = lambda M,enc: R*np.sqrt(.19*Q/W+M*enc**2)/(Q/W)
    xs=[base+enc*z for enc in GRID]
    points=[exact_width(x) for x in xs]
    estimators=[BinnedSpectrum(x) for x in xs]
    for point,est in zip(points,estimators):
        assert abs(est.evaluate(np.ones(len(m)))[0]-point["dominant_R_pct"])<.001
    boot=np.empty((3000,len(GRID)))
    rng=np.random.default_rng(340031)
    for i in range(len(boot)):
        counts=np.bincount(rng.integers(len(m),size=len(m)),minlength=len(m))
        for j,est in enumerate(estimators):
            boot[i,j]=est.evaluate(counts)[0]
    np.savez_compressed(directory/"bootstrap.npz",grid=GRID,widths=boot)
    for j,(enc,p,x) in enumerate(zip(GRID,points,xs)):
        v=np.array([1.,1.,1.,1.,enc])
        assert abs(v@cov@v - x.var(ddof=1)) < .01
        model_var=base.var(ddof=1)+(W*enc)**2*m.mean()
        p.update(enc=int(enc),CI95=np.nanpercentile(boot[:,j],[2.5,97.5]).tolist(),
                 n_boot_defined=int(np.isfinite(boot[:,j]).sum()),se=float(np.nanstd(boot[:,j],ddof=1)),
                 R_sigma_pct=R*x.std(ddof=1)/x.mean(),total_variance_model_keV2=model_var,
                 measured_variance_keV2=x.var(ddof=1),analytic_R_pct=R*np.sqrt(model_var)/base.mean(),
                 design_gaussian_pct=cdr(m.mean(),enc))
    thresholds=np.array([crossing(sample) for sample in boot])
    source=np.array(source)
    result=dict(reused_selected=reused["selected"] if reused else 0,
                batch_count=len(raw_batches),active_radius_mm=ACTIVE_RADIUS_MM,readout_summary=layout["summary"],
                layout_sha256=layout["layout_sha256"],boundary_checks=boundary_checks,
                max_vertex_radius_mm=ACTIVE_RADIUS_MM*np.sqrt(source[:,0].max()),active_length_mm=1600.,generated=generated,truth_full=full,selected=len(m),out_of_domain=unavailable,
                uniform_vertex_ks_p=[kstest(source[:,j],"uniform").pvalue for j in (0,1)],
                direction_mean=source[:,2:4].mean(axis=0).tolist(),mean_u=source[:,4].mean(),
                M_mean=m.mean(),M_quantiles=np.percentile(m,[0,25,50,75,100]).tolist(),
                variance_parts=["Edep-Q","-NIEL","W*Nprimary-Eion","W*(Nselected-Nprimary)","W*noise_at_1e"],
                covariance_keV2=cov.tolist(),Fano_predicted_keV2=.19*W*arr("eion_keV").mean(),
                zero_var_keV2=base.var(ddof=1),mean0_keV=base.mean(),paired_sha256=sha256(directory/"paired.csv"),
                bootstrap_sha256=sha256(directory/"bootstrap.npz"),points=points,
                threshold=crossing([p["dominant_R_pct"] for p in points]),
                threshold_CI=np.nanpercentile(thresholds,[2.5,97.5]).tolist(),
                threshold_SE=float(np.nanstd(thresholds,ddof=1)),
                threshold_n_defined=int(np.isfinite(thresholds).sum()),
                gaussian_threshold=float(np.sqrt(((base.mean()/R)**2-base.var(ddof=1))/(W**2*m.mean()))))
    (directory/"results.json").write_text(json.dumps(result,indent=2)+"\n")

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("directory",type=Path)
    run(parser.parse_args().directory)
