"""Collect a fixed number of contained Q-value single electrons in the SeF6 geometry."""
import argparse
import csv
import json
import subprocess
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace

from studies.energy_resolution.pilot_response import load_layout, respond_event, sha256
from studies.energy_resolution.tools.collect_sef6 import ACTIVE_RADIUS_MM, CONFIG, CT, Q
from studies.energy_resolution.tools.run_core_pilot import ROOT, run_point


def collect_shard(args):
    shard, target, directory, layout_path = args
    layout = load_layout(layout_path, CONFIG / "readable_mask_sef6_900_all.json")
    records = []
    batch = shard
    generated = full = 0
    while len(records) < target:
        n = min(200, target - len(records))
        point = dict(id=f"batch-{batch:05d}", particle="e-", geometry="large", energy_keV=Q,
                     source_mode="mono_volume", tpc_radius_cm=ACTIVE_RADIUS_MM / 10,
                     random_seed=51000000+batch, ionization_seed=52000000+batch,
                     retain_out_of_domain_deposits=True)
        manifest = run_point(point, SimpleNamespace(output_root=directory, events=n,
                             pressure_bar=10., gas="Se82F6", executable=ROOT/"build/gasTPC", timeout=600))
        path = directory / point["id"]
        if manifest["status"] != "COMPLETE":
            raise RuntimeError(str(path))
        with (path/"deposit_events.csv").open() as stream:
            events = [e for e in csv.DictReader(stream) if abs(float(e["edep_total_keV"])-Q) <= .001*Q]
        ids = {e["eventID"] for e in events}
        steps = defaultdict(list)
        with (path/"deposit_steps.csv").open() as stream:
            for s in csv.DictReader(stream):
                if s["eventID"] in ids:
                    steps[s["eventID"]].append(s)
        for e in events:
            record, _ = respond_event(e, steps[e["eventID"]], layout, 53000000+batch,
                                      54000000+batch, CT, 32., batch_assignment=True)
            assert int(e["primary_count"]) == 1 and record["conservation_error"] == 0
            if record["status"] == "OK":
                records.append(dict(batch=batch, **record))
        generated += n
        full += len(events)
        batch += 4
    return generated, full, records


def collect(directory, layout_path, target):
    if target < 4:
        raise ValueError("Specify at least four selected events")
    directory.mkdir(exist_ok=False)
    started = time.monotonic()
    shards = [(i+1, target//4 + (i < target%4), directory, layout_path) for i in range(4)]
    with ProcessPoolExecutor(max_workers=4) as pool:
        samples = list(pool.map(collect_shard, shards))
    rows = sorted((r for _, _, group in samples for r in group), key=lambda r:(r["batch"],r["event_id"]))
    assert len(rows) == target
    with (directory/"paired.csv").open("w") as stream:
        wr = csv.DictWriter(stream, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    summary = dict(generated=sum(g for g,_,_ in samples),truth_full=sum(f for _,f,_ in samples),
                   selected=target, seconds=time.monotonic()-started, layout_sha256=sha256(layout_path),
                   binary_sha256=sha256(ROOT/"build/gasTPC"), paired_sha256=sha256(directory/"paired.csv"),
                   git_revision=subprocess.check_output(["git","rev-parse","HEAD"],text=True,cwd=ROOT).strip())
    (directory/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(summary,flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("directory",type=Path)
    cli.add_argument("layout",type=Path)
    cli.add_argument("--target",type=int,default=10000)
    args = cli.parse_args()
    collect(args.directory.resolve(),args.layout.resolve(),args.target)
