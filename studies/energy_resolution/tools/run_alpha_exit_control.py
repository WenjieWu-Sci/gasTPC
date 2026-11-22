"""Repeat the archived assembly transport and replay each transmitted alpha at full energy."""
import argparse
import json
import subprocess
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from studies.energy_resolution.tools.phase2_alpha_response import reconstruct
from studies.energy_resolution.tools.run_core_pilot import ROOT, sha256

BINARY = ROOT/"build/gasTPC"
PHASE = ["x_mm", "y_mm", "z_mm", "dir_x", "dir_y", "dir_z"]


def simulate(directory, config, count):
    directory.mkdir(parents=True, exist_ok=False)
    config = dict(config, output_file=str(directory/"deposit"), record_entry_direction=True)
    (directory/"config.json").write_text(json.dumps(config,indent=2))
    (directory/"run.mac").write_text(f"/run/beamOn {count}\n")
    with (directory/"stdout.log").open("w") as out, (directory/"stderr.log").open("w") as err:
        subprocess.run([BINARY, "--config", "config.json", "run.mac"], cwd=directory,
                       stdout=out, stderr=err, check=True, timeout=1800)
    events=pd.read_csv(directory/"deposit_events.csv")
    np.testing.assert_array_equal(events.eventID, np.arange(count))
    files={f.name:sha256(f) for f in directory.glob("deposit_*.csv")}
    manifest=dict(status="COMPLETE",config=config,completed_events=count,output_sha256=files,
                  executable_sha256=sha256(BINARY))
    (directory/"manifest.json").write_text(json.dumps(manifest,indent=2))
    return pd.read_csv(directory/"deposit_entry.csv")


def point(task):
    baseline, target, row, index = task
    name=f"{row['gas']}-{row['bar']:g}bar"
    old=baseline/"events"/name
    capture=target/"capture"/name
    replay=target/"events"/name
    arch=json.loads((old/"manifest.json").read_text())
    cfg=arch["config"]
    assert arch["status"]=="COMPLETE" and cfg==json.loads((old/"config.json").read_text())
    if (capture/"manifest.json").exists():
        manifest=json.loads((capture/"manifest.json").read_text())
        assert manifest["status"]=="COMPLETE" and manifest["completed_events"]==arch["completed_events"]
        assert manifest["config"]==dict(cfg,output_file=str(capture/"deposit"),record_entry_direction=True)
        assert sha256(capture/"deposit_entry.csv")==manifest["output_sha256"]["deposit_entry.csv"]
        hit=pd.read_csv(capture/"deposit_entry.csv")
    else:
        hit=simulate(capture,cfg,arch["completed_events"])
    for f in ["deposit_events.csv","deposit_primaries.csv","deposit_steps.csv"]:
        assert sha256(capture/f)==arch["output_sha256"][f], (name,f)
    old_entry=pd.read_csv(old/"deposit_entry.csv")
    np.testing.assert_array_equal(hit.eventID,old_entry.eventID)
    np.testing.assert_allclose(hit[old_entry.columns],old_entry,atol=1e-7,rtol=0)
    assert hit.eventID.is_unique
    np.testing.assert_allclose(np.linalg.norm(hit[PHASE[3:]],axis=1),1.,atol=1e-12,rtol=0)
    print(name,"verified original assembly",len(hit),flush=True)
    control=simulate(replay,dict(cfg,alpha_exit_file=str(capture/"deposit_entry.csv")),len(hit))
    np.testing.assert_array_equal(control.eventID,np.arange(len(hit)))
    np.testing.assert_allclose(control.entry_keV,5486.,atol=1e-8,rtol=0)
    launch=hit[PHASE].copy()
    launch.loc[launch.dir_z<0,"z_mm"]+=1.e-6
    np.testing.assert_allclose(control[PHASE],launch,atol=1e-8,rtol=0)
    mapping=pd.DataFrame(dict(replay_event=control.eventID,assembly_event=hit.eventID))
    mapping.to_csv(replay/"source-event-map.csv",index=False)
    tr=Path(row["transport"])
    assert sha256(tr)==row["transport_sha256"]
    meta=json.loads((old/"response-summary.json").read_text())
    assert sha256(old/"phase2-response.csv")==meta["output_sha256"]==row["response_sha256"]
    reconstruct(replay,baseline/"phase2-layout.json",tr,meta["diffusion_seed"],64000000+index,hit.eventID.to_numpy())
    print(name,"complete",len(hit),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline",type=Path)
    parser.add_argument("target",type=Path)
    parser.add_argument("--workers",type=int,default=8)
    parser.add_argument("--point")
    args=parser.parse_args()
    rows=pd.read_csv(args.baseline/"report/phase2-alpha-validation.csv").to_dict("records")
    tasks=[(args.baseline.resolve(),args.target.resolve(),r,i) for i,r in enumerate(rows)
           if not args.point or args.point==f"{r['gas']}-{r['bar']:g}bar"]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(point,tasks))
