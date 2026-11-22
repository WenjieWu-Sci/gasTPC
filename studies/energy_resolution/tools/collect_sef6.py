"""Collect the first 1000 truth-full and readable Se-82 events in generation order."""
import argparse
import csv
import json
import math
import subprocess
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

def collect(directory):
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
                     layout_sha256=layout["sha256"], binary_sha256=sha256(ROOT/"build/gasTPC"),
                     commit=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip())
    (directory/"reference.json").write_text(json.dumps(reference,indent=2))
    accepted = generated = full = 0
    batch = 0
    while accepted < 1000:
        batch += 1
        count = min(100, max(1, 1000-accepted))
        point = dict(POINTS[5], id=f"batch-{batch:04d}", source_mode="bb0nu_volume",
                     tpc_radius_cm=ACTIVE_RADIUS_MM/10, retain_out_of_domain_deposits=True,
                     random_seed=41000000+batch, ionization_seed=42000000+batch)
        manifest = run_point(point, SimpleNamespace(output_root=directory,events=count,pressure_bar=10.,
                             gas="Se82F6",executable=ROOT/"build/gasTPC",timeout=600))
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
                record, channels = respond_event(event, steps[event["eventID"]], layout,
                            43000000+batch,44000000+batch,CT,32.,batch_assignment=True)
                if writer is None:
                    writer = csv.DictWriter(stream,fieldnames=list(record))
                    writer.writeheader()
                writer.writerow(record)
                accepted += record["status"]=="OK"
                assert record["conservation_error"]==0
        generated += count
        full += len(events)
        print(batch,generated,full,accepted,flush=True)
    assert accepted==1000

if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("output",type=Path)
    collect(parser.parse_args().output.resolve())
