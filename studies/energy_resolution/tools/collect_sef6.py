"""Collect the requested number of truth-full and readable Se-82 events in generation order."""
import argparse
import csv
import json
import math
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor
from collections import defaultdict
from pathlib import Path
from types import SimpleNamespace

from studies.energy_resolution.layout import generate_large, write_layout
from studies.energy_resolution.pilot_response import load_layout, respond_event, sha256
from studies.energy_resolution.tools.run_core_pilot import POINTS, ROOT, run_point

Q = 2997.9
T = 293.15
FIELD = 400.
CT = 10 * math.sqrt(2 * 8.617333262e-5 * T / FIELD)  # mm/sqrt(cm)
ACTIVE_RADIUS_MM = 445.0
READOUT_DIAMETER_MM = 900.0
CONFIG = ROOT / "studies/energy_resolution/config"

def run_batch(args):
    directory, batch, count, executable = args
    started = time.monotonic()
    accepted = 0
    point = dict(POINTS[5], id=f"batch-{batch:04d}", source_mode="bb0nu_volume",
                 tpc_radius_cm=ACTIVE_RADIUS_MM/10, retain_out_of_domain_deposits=True,
                 random_seed=41000000+batch, ionization_seed=42000000+batch)
    manifest = run_point(point, SimpleNamespace(output_root=directory,events=count,pressure_bar=10.,
                         gas="Se82F6",executable=executable,timeout=600))
    out = directory/point["id"]
    if manifest["status"] != "COMPLETE":
        raise RuntimeError(f"Deposit batch failed: {out}")
    flags = (out/"stdout.log").read_text()
    assert all(f in flags for f in ["W_eV=32 ", "F=0.19 ", "material=Se82F6Gas", "P_abs_bar=10"])
    with (out/"deposit_events.csv").open() as stream:
        events = [r for r in csv.DictReader(stream) if abs(float(r["edep_total_keV"])-Q) <= .001*Q]
    ids = {e["eventID"] for e in events}
    steps = defaultdict(list)
    with (out/"deposit_steps.csv").open() as stream:
        for row in csv.DictReader(stream):
            if row["eventID"] in ids:
                steps[row["eventID"]].append(row)
    with (out/"response.csv").open("w") as stream:
        writer = None
        for event in events:
            record, channels = respond_event(event, steps[event["eventID"]], worker_layout,
                        43000000+batch,44000000+batch,CT,32.,batch_assignment=True)
            if writer is None:
                writer = csv.DictWriter(stream,fieldnames=list(record))
                writer.writeheader()
            writer.writerow(record)
            accepted += record["status"]=="OK"
            assert record["conservation_error"]==0
    return count, len(events), accepted, time.monotonic() - started


def initialize_worker(layout_path, mask):
    global worker_layout
    worker_layout = load_layout(layout_path, mask)


def reuse_batches(directory, previous, reference):
    old_reference = json.loads((previous/"reference.json").read_text())
    for key, expected in reference.items():
        if key not in {"commit","target_selected","workers"} and old_reference.get(key) != expected:
            raise ValueError(f"Parent campaign mismatch: {key}")
    old = json.loads((previous/"results.json").read_text())
    if old["paired_sha256"] != sha256(previous/"paired.csv"):
        raise ValueError("Parent event table checksum mismatch")
    batches = sorted(previous.glob("batch-*"))
    for i, batch in enumerate(batches, start=1):
        m = json.loads((batch/"manifest.json").read_text())
        assert m["status"] == "COMPLETE" and batch.name == f"batch-{i:04d}"
        assert all(sha256(batch/name)==digest for name,digest in m["output_sha256"].items())
        (directory/batch.name).symlink_to(batch.resolve(), target_is_directory=True)
    return len(batches), old


def collect(directory, target, previous, workers, executable=ROOT/"build/gasTPC"):
    if target <= 0 or workers <= 0:
        raise ValueError("Positive target and worker count required")
    directory.mkdir(exist_ok=False)
    n = Q * 1000 / 32
    benchmark = 235.4820045 * math.sqrt(.19*n + 25*30**2) / n
    assert abs(benchmark-.51) < .01
    mask = CONFIG / "readable_mask_sef6_900_all.json"
    generated = generate_large(CONFIG / "layout_sef6_900.json", mask)
    layout_path = directory / "readout-layout.json"
    write_layout(generated, layout_path, directory / "readout-summary.json")
    layout = load_layout(layout_path, mask)
    summary = generated["summary"]
    assert summary["diameter_mm"] == READOUT_DIAMETER_MM and summary["pitch_mm"] == 12
    assert summary["maximum_radial_sag_mm"] < READOUT_DIAMETER_MM/2 - ACTIVE_RADIUS_MM
    assert summary["edge_clipped_cell_count"] > 0
    assert summary["ideal_test_readable_count"] == summary["cell_count"]
    reference = dict(cdr_pct=benchmark, charge=n, T_K=T, field_V_cm=FIELD, pressure_bar=10,
                     active_radius_mm=ACTIVE_RADIUS_MM, active_length_mm=1600., readout_diameter_mm=READOUT_DIAMETER_MM,
                     mask_sha256=sha256(mask), CT_mm_sqrt_cm=CT, K0_cm2_Vs=[.444,.430],
                     ion_v_cm_s=[k*1.01325/10*T/273.15*FIELD for k in (.444,.430)],
                     layout_sha256=layout["sha256"], binary_sha256=sha256(executable),
                     commit=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip())
    accepted = generated = full = batch = 0
    reference["target_selected"] = target
    reference["workers"] = workers
    if previous:
        batch, old = reuse_batches(directory, previous, reference)
        generated, full, accepted = old["generated"], old["truth_full"], old["selected"]
        if accepted >= target:
            raise ValueError("Target must exceed the reused sample")
        reference["reused"] = dict(path=str(previous), batches=batch, selected=accepted,
                                   generated=generated, truth_full=full,
                                   paired_sha256=old["paired_sha256"])
    (directory/"reference.json").write_text(json.dumps(reference,indent=2))
    with ProcessPoolExecutor(max_workers=workers, initializer=initialize_worker,
                             initargs=(layout_path, mask)) as pool:
        while accepted < target:
            # Even 100% acceptance in this wave cannot exceed the remaining target.
            budget = min(target-accepted, 100*workers)
            jobs = []
            while budget:
                count = min(100, budget)
                batch += 1
                jobs.append((directory, batch, count, executable))
                budget -= count
            for job, (count, truth, keep, elapsed) in zip(jobs,pool.map(run_batch,jobs)):
                generated += count
                full += truth
                accepted += keep
                print(job[1],generated,full,accepted,round(elapsed,3),flush=True)
    assert accepted==target

if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("output",type=Path)
    parser.add_argument("--target",type=int,default=1000)
    parser.add_argument("--reuse",type=Path)
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--executable",type=Path,default=ROOT/"build/gasTPC",
                        help="Use the identical simulation binary when extending saved batches")
    args=parser.parse_args()
    collect(args.output.resolve(),args.target,args.reuse.resolve() if args.reuse else None,args.workers,args.executable.resolve())
