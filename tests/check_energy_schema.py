#!/usr/bin/env python3
"""Read back S2d-1 CSV schema and energy/electron conservation checks."""
from __future__ import annotations
import argparse
import csv
import json
import math
from collections import defaultdict
from pathlib import Path

STEP_PREFIX = ["eventID", "trackID", "pdg", "x_mm", "y_mm", "z_mm", "edep_keV", "n_e", "creator"]
STEP_SUFFIX = ["niel_keV", "eion_keV", "n_e_primary", "drift_cm"]
EVENT_PREFIX = ["eventID", "n_hits", "edep_total_keV", "zmin_mm", "zmax_mm", "rmax_mm", "x0_mm", "y0_mm", "z0_mm", "theta_deg", "phi_deg"]
EVENT_SUFFIX = ["niel_total_keV", "eion_total_keV", "n_e_primary_total", "n_e_surviving_total", "primary_count"]
PRIMARIES_PREFIX = ["eventID", "primary_index", "pdg", "kinetic_keV", "x0_mm", "y0_mm", "z0_mm", "dir_x", "dir_y", "dir_z"]


def close(a, b, scale=1.0):
    # RunAction's default stream precision rounds each printed energy; this is
    # only a readback tolerance, never a NIEL calculation tolerance.
    return math.isclose(a, b, rel_tol=1e-6, abs_tol=1e-3)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", type=Path, required=True)
    ap.add_argument("--prefix", default="probe")
    ap.add_argument("--requested-events", type=int, required=True)
    ap.add_argument("--noble", action="store_true", help="require primary=surviving for Ar/Xe")
    ap.add_argument("--active-length-cm", type=float, default=None)
    args = ap.parse_args()
    root = args.run_dir
    steps_path = root / f"{args.prefix}_steps.csv"
    events_path = root / f"{args.prefix}_events.csv"
    summary_path = root / f"{args.prefix}_summary.csv"
    with steps_path.open(newline="") as f:
        reader = csv.DictReader(f)
        assert reader.fieldnames == STEP_PREFIX + STEP_SUFFIX, reader.fieldnames
        steps = list(reader)
    with events_path.open(newline="") as f:
        reader = csv.DictReader(f)
        assert reader.fieldnames == EVENT_PREFIX + EVENT_SUFFIX, reader.fieldnames
        events = list(reader)
    assert len(events) == args.requested_events, (len(events), args.requested_events)
    by_event = defaultdict(lambda: [0.0, 0.0, 0.0, 0, 0, 0])
    pure_niel_steps = 0
    zero_eion_events = 0
    max_residual = 0.0
    for row in steps:
        values = {k: float(row[k]) for k in ["edep_keV", "niel_keV", "eion_keV"]}
        assert all(math.isfinite(x) and x >= 0 for x in values.values()), row
        residual = abs(values["edep_keV"] - values["niel_keV"] - values["eion_keV"])
        max_residual = max(max_residual, residual)
        assert close(values["edep_keV"], values["niel_keV"] + values["eion_keV"], values["edep_keV"]), row
        drift = float(row["drift_cm"])
        assert math.isfinite(drift) and drift >= 0, row
        if args.active_length_cm is not None:
            assert drift <= args.active_length_cm, row
        primary, surviving = int(row["n_e_primary"]), int(row["n_e"])
        assert primary >= surviving >= 0, row
        if args.noble:
            assert primary == surviving, row
        if values["edep_keV"] > 0 and values["eion_keV"] == 0:
            pure_niel_steps += 1
        eid = int(row["eventID"])
        by_event[eid][0] += values["edep_keV"]
        by_event[eid][1] += values["niel_keV"]
        by_event[eid][2] += values["eion_keV"]
        by_event[eid][3] += primary
        by_event[eid][4] += surviving
        by_event[eid][5] += 1
    for row in events:
        eid = int(row["eventID"])
        totals = by_event[eid]
        assert int(row["n_hits"]) == totals[5], (eid, row["n_hits"], totals[5])
        for key, index in [("edep_total_keV", 0), ("niel_total_keV", 1), ("eion_total_keV", 2)]:
            assert close(float(row[key]), totals[index], totals[0]), (eid, key, row[key], totals[index])
        assert int(row["n_e_primary_total"]) == totals[3]
        assert int(row["n_e_surviving_total"]) == totals[4]
        assert int(row["n_e_primary_total"]) >= int(row["n_e_surviving_total"]) >= 0
        if args.noble:
            assert int(row["n_e_primary_total"]) == int(row["n_e_surviving_total"])
        if totals[5] == 0:
            assert float(row["edep_total_keV"]) == 0 and float(row["niel_total_keV"]) == 0 and float(row["eion_total_keV"]) == 0
            assert int(row["n_e_primary_total"]) == 0 and int(row["n_e_surviving_total"]) == 0
            assert float(row["zmin_mm"]) == -999.0 and float(row["zmax_mm"]) == -999.0 and float(row["rmax_mm"]) == -999.0
        if totals[2] == 0:
            zero_eion_events += 1
    primary_rows = defaultdict(list)
    primaries_path = root / f"{args.prefix}_primaries.csv"
    if primaries_path.is_file():
        with primaries_path.open(newline="") as f:
            reader = csv.DictReader(f)
            assert reader.fieldnames == PRIMARIES_PREFIX, reader.fieldnames
            for row in reader:
                eid = int(row["eventID"])
                primary_rows[eid].append(row)
        for eid, rows in primary_rows.items():
            assert [int(row["primary_index"]) for row in rows] == list(range(len(rows)))
            for row in rows:
                assert math.isfinite(float(row["kinetic_keV"])) and float(row["kinetic_keV"]) >= 0
                norm = sum(float(row[key])**2 for key in ["dir_x", "dir_y", "dir_z"])
                assert math.isclose(norm, 1.0, rel_tol=1e-6, abs_tol=1e-6)
    for row in events:
        eid = int(row["eventID"])
        assert int(row["primary_count"]) == len(primary_rows[eid]), (eid, row["primary_count"], len(primary_rows[eid]))

    summary = {}
    with summary_path.open() as f:
        for line in f:
            if line.startswith("# ") and "," in line:
                key, value = line[2:].strip().split(",", 1)
                summary[key] = float(value)
    assert int(summary["Events"]) == len(events)
    assert int(summary["TotalHits"]) == len(steps)
    assert close(summary["TotalEdep_keV"], sum(v[0] for v in by_event.values()))
    assert close(summary["TotalNIEL_keV"], sum(v[1] for v in by_event.values()))
    assert close(summary["TotalEion_keV"], sum(v[2] for v in by_event.values()))
    assert int(summary["TotalElectrons"]) == sum(v[4] for v in by_event.values())
    assert int(summary["TotalPrimaryElectrons"]) == sum(v[3] for v in by_event.values())
    result = {
        "status": "PASS",
        "requested_events": args.requested_events,
        "completed_events": len(events),
        "step_rows": len(steps),
        "pure_niel_steps": pure_niel_steps,
        "zero_eion_events": zero_eion_events,
        "max_energy_identity_residual_keV": max_residual,
        "old_step_columns_preserved": STEP_PREFIX,
        "new_step_columns": STEP_SUFFIX,
        "old_event_columns_preserved": EVENT_PREFIX,
        "new_event_columns": EVENT_SUFFIX,
        "noble_primary_equals_surviving": args.noble,
        "root_runtime_checked": False,
        "active_length_cm": args.active_length_cm,
        "primary_file_checked": primaries_path.is_file(),
        "primary_rows": sum(len(v) for v in primary_rows.values()),
    }
    (root / "schema-validation.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
