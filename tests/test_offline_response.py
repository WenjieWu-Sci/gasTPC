#!/usr/bin/env python3
"""End-to-end and negative validation for the S4-2b offline response flow."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import sys

import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from studies.energy_resolution.layout import (  # noqa: E402
    generate_array98,
    read_json,
    sha256_file,
    write_layout,
)
from studies.energy_resolution.offline_response import (  # noqa: E402
    EVENT_COLUMNS,
    STEP_COLUMNS,
)

RUN_RESPONSE = ROOT / "studies/energy_resolution/tools/run_response.py"
LAYOUT98_CONFIG = ROOT / "studies/energy_resolution/config/layout_98_ideal.json"
MASK98 = ROOT / "studies/energy_resolution/config/readable_mask_ideal_98_all.json"
RESPONSE_AR = ROOT / "studies/energy_resolution/config/response_synthetic_ar.json"
LARGE_CONFIG = ROOT / "studies/energy_resolution/config/layout_large_ideal.json"
LARGE_MASK = ROOT / "studies/energy_resolution/config/readable_mask_ideal_large_all.json"


class Audit:
    def __init__(self):
        self.checks = 0
        self.rows = []

    def check(self, condition, name):
        self.checks += 1
        if not condition:
            raise AssertionError(name)

    def reject(self, result, expected, name):
        self.checks += 1
        if result.returncode == 0 or expected not in result.stderr:
            raise AssertionError(f"{name}: rc={result.returncode}, stderr={result.stderr}")

    def row(self, category, metric, observed, expected=None):
        self.rows.append({"category": category, "metric": metric,
                          "observed": observed, "expected": expected})


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2) + "\n")


def step(event_id, x, y, primary, surviving=None, drift=4.0, edep=None, niel=0.0):
    surviving = primary if surviving is None else surviving
    edep = float(primary) if edep is None else float(edep)
    return {
        "eventID": str(event_id), "trackID": "1", "pdg": "1000020040",
        "x_mm": repr(float(x)), "y_mm": repr(float(y)), "z_mm": "0.0",
        "edep_keV": repr(edep), "n_e": str(surviving), "creator": "0",
        "niel_keV": repr(float(niel)), "eion_keV": repr(edep - niel),
        "n_e_primary": str(primary), "drift_cm": repr(float(drift)),
    }


def event(event_id, steps):
    return {
        "eventID": str(event_id), "n_hits": str(len(steps)),
        "edep_total_keV": repr(math.fsum(float(row["edep_keV"]) for row in steps)),
        "zmin_mm": "0.0", "zmax_mm": "0.0", "rmax_mm": "0.0",
        "x0_mm": "0.0", "y0_mm": "0.0", "z0_mm": "0.0",
        "theta_deg": "0.0", "phi_deg": "0.0",
        "niel_total_keV": repr(math.fsum(float(row["niel_keV"]) for row in steps)),
        "eion_total_keV": repr(math.fsum(float(row["eion_keV"]) for row in steps)),
        "n_e_primary_total": str(sum(int(row["n_e_primary"]) for row in steps)),
        "n_e_surviving_total": str(sum(int(row["n_e"]) for row in steps)),
    }


def write_csv(path, columns, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def run_cli(args, steps, events, response_config, layout, layout_config, mask,
            source_config, output, expected_steps_hash=None, expected_events_hash=None,
            source_run_id="s4-2b-synthetic-test"):
    command = [
        sys.executable, str(RUN_RESPONSE),
        "--run-steps", str(steps), "--run-events", str(events),
        "--run-steps-sha256", expected_steps_hash or sha256_file(steps),
        "--run-events-sha256", expected_events_hash or sha256_file(events),
        "--source-config", str(source_config), "--source-run-id", source_run_id,
        "--layout", str(layout), "--layout-config", str(layout_config),
        "--mask", str(mask), "--response-config", str(response_config),
        "--output-dir", str(output), "--repo-root", str(ROOT),
    ]
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    return subprocess.run(command, text=True, capture_output=True, check=False,
                          env=env, timeout=args.timeout)


def parse_success(result):
    if result.returncode != 0:
        raise RuntimeError(result.stderr)
    return json.loads(result.stdout)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--s3-1-dir", type=Path, required=True)
    parser.add_argument("--array98-layout", type=Path, required=True)
    parser.add_argument("--large-layout", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--timeout", type=int, default=300)
    args = parser.parse_args()
    if args.work_dir.exists() and any(args.work_dir.iterdir()):
        raise RuntimeError("work-dir must be new or empty")
    args.work_dir.mkdir(parents=True, exist_ok=True)
    audit = Audit()

    # Explicit synthetic mask: the second (veto) cell is unreadable, roles are untouched.
    mask_value, _ = read_json(MASK98)
    mask_value["mask_id"] = "synthetic-test-mask-second-unreadable"
    second_channel = list(mask_value["selection"]["entries"])[1]
    mask_value["selection"]["entries"][second_channel] = False
    custom_mask = args.work_dir / "fixtures/custom-mask.json"
    write_json(custom_mask, mask_value)
    custom_layout_value = generate_array98(LAYOUT98_CONFIG, custom_mask, ROOT)
    custom_layout = args.work_dir / "fixtures/custom-layout.json"
    write_layout(custom_layout_value, custom_layout, args.work_dir / "fixtures/custom-layout-summary.json")
    first_cell = custom_layout_value["cells"][0]
    second_cell = custom_layout_value["cells"][1]
    third_cell = custom_layout_value["cells"][2]
    audit.check(second_cell["role"] == "veto" and not second_cell["readable"]
                and first_cell["role"] == "sensitive" and first_cell["readable"],
                "explicit mask, not role, determines readability")

    response_value, _ = read_json(RESPONSE_AR)
    response_value["response_id"] = "synthetic-accounting-response"
    response_value["attachment_mode"] = "from_input"
    response_value["region_fraction"] = 0.5
    response_value["transport"]["CT_mm_per_sqrt_cm"] = 0.0
    accounting_config = args.work_dir / "fixtures/accounting-response.json"
    write_json(accounting_config, response_value)
    source_config = args.work_dir / "fixtures/source.json"
    write_json(source_config, {"gas": "Ar", "gas_pressure_bar": 1.0,
                               "field_strength_V_per_cm": 0.0})

    events = {}
    steps = {}
    steps[0] = [
        step(0, *first_cell["center_mm"], 600),
        step(0, *third_cell["center_mm"], 400),
    ]
    events[0] = event(0, steps[0])
    steps[1] = []
    events[1] = event(1, [])
    steps[2] = [step(2, *first_cell["center_mm"], 0, edep=0)]
    events[2] = event(2, steps[2])
    steps[3] = [
        step(3, *first_cell["center_mm"], 100, surviving=80),
        step(3, 10000, 10000, 100, surviving=100),
        step(3, *second_cell["center_mm"], 50, surviving=40),
    ]
    events[3] = event(3, steps[3])
    shared_edge = [(first_cell["center_mm"][0] + second_cell["center_mm"][0]) / 2.0,
                   (first_cell["center_mm"][1] + second_cell["center_mm"][1]) / 2.0]
    steps[4] = [step(4, *shared_edge, 100)]
    events[4] = event(4, steps[4])
    order = [3, 1, 4, 0, 2]
    accounting_steps = args.work_dir / "fixtures/accounting_steps.csv"
    accounting_events = args.work_dir / "fixtures/accounting_events.csv"
    write_csv(accounting_steps, STEP_COLUMNS, [row for index in order for row in steps[index]])
    write_csv(accounting_events, EVENT_COLUMNS, [events[index] for index in order])

    accounting_output = args.work_dir / "accounting-response"
    result = run_cli(args, accounting_steps, accounting_events, accounting_config,
                     custom_layout, LAYOUT98_CONFIG, custom_mask, source_config, accounting_output)
    summary = parse_success(result)
    event_rows = read_csv(accounting_output / "response_events.csv")
    cell_rows = read_csv(accounting_output / "response_cells.csv")
    audit.check([int(row["event_id"]) for row in event_rows] == [0, 1, 2, 3, 4],
                "event output is canonical numeric order despite input ordering")
    by_id = {int(row["event_id"]): row for row in event_rows}
    e0 = by_id[0]
    audit.check(e0["status"] == "OK" and e0["M"] == "1"
                and float(e0["actual_selected_e"]) == 600
                and float(e0["actual_unselected_readable_e"]) == 400,
                "non-equal qbar weights select 600/1000 without renormalization")
    audit.check(float(e0["qhat0"]) == 600 and float(e0["Ehat0_keV"]) == 15.84,
                "ENC0 preserves integer charge and W is applied only to Ehat")
    audit.check(math.isclose(float(e0["qhat70"]),
                             float(e0["qhat0"]) + float(e0["noise_sum"]), abs_tol=1e-12)
                and math.isclose(float(e0["Ehat70_keV"]),
                                 26.4 * float(e0["qhat70"]) / 1000.0, abs_tol=1e-12),
                "ENC0/70 and Ehat pairing")
    event0_cells = [row for row in cell_rows if row["event_id"] == "0"]
    audit.check(len(event0_cells) == 1 and event0_cells[0]["cell_id"] == first_cell["cell_id"],
                "one noise draw for one selected cell despite two input steps")
    e4 = by_id[4]
    event4_cells = [row for row in cell_rows if row["event_id"] == "4"]
    audit.check(e4["status"] == "OK" and float(e4["actual_selected_e"]) == 100
                and len(event4_cells) == 1 and event4_cells[0]["cell_id"] == first_cell["cell_id"]
                and event4_cells[0]["role"] == "sensitive",
                "sigma=0 shared edge has one reviewed owner and preserves cell metadata")
    audit.check(by_id[1]["status"] == "ZERO_DEPOSITION" and by_id[1]["qhat0"] == ""
                and by_id[1]["peak_eligible"] == "False",
                "zero-deposition event is retained but excluded from peak statistics")
    audit.check(by_id[2]["status"] == "ZERO_PRIMARY" and by_id[2]["hit_count"] == "1"
                and by_id[2]["qhat0"] == "", "zero-primary hit event is retained and undefined")
    e3 = by_id[3]
    audit.check(e3["status"] == "REGION_UNATTAINABLE" and e3["qhat0"] == ""
                and e3["primary_total"] == "250" and e3["surviving_total"] == "220"
                and e3["attachment_loss"] == "30", "unreachable and attachment accounting")
    audit.check(float(e3["actual_unselected_readable_e"]) == 80
                and float(e3["actual_unreadable_e"]) == 40
                and float(e3["actual_outside_e"]) == 100
                and float(e3["actual_conservation_error_e"]) == 0,
                "unselected/unreadable/outside/attachment are mutually exclusive")
    audit.check(all(float(row["actual_conservation_error_e"]) == 0
                    and abs(float(row["expected_conservation_error_e"])) < 1e-10
                    for row in event_rows), "all synthetic actual and expected ledgers close")
    counts = summary["counts"]
    audit.check(counts["requested_events"] == 5 and counts["completed_events"] == 5
                and counts["ok_events"] == 2 and counts["zero_deposition_events"] == 1
                and counts["zero_primary_events"] == 1 and counts["region_unattainable_events"] == 1,
                "manifest requested/completed/physical-selection counts")
    manifest = json.loads((accounting_output / "response_manifest.json").read_text())
    audit.check(manifest["schema_version"] == "offline-response-manifest-v1"
                and manifest["manifest_kind"] == "OFFLINE_RESPONSE_ONLY_NOT_GEANT4_RUN_MANIFEST"
                and manifest["source_geant4_manifest_status"] == "OPEN_NOT_CONSUMED",
                "manifest is explicitly offline-only")
    audit.check(manifest["W_F_ENC"] == {
        "w_value_eV": 26.4, "fano_factor": 0.16, "enc_e_rms": 70.0,
        "note": "W is used only for Ehat=W*Qhat/1000; F is provenance, not redrawn"},
                "manifest W/F/ENC identity and no-redraw rule")
    audit.check(manifest["provenance"]["dirty"] is True
                and manifest["provenance"]["code_revision"] ==
                "f900920052524107b842e747c18b4adf33f43008",
                "pre-review code revision and dirty provenance recorded")
    audit.check(manifest["outputs"]["response_events.csv"]["sha256"] ==
                sha256_file(accounting_output / "response_events.csv")
                and manifest["outputs"]["response_cells.csv"]["sha256"] ==
                sha256_file(accounting_output / "response_cells.csv")
                and (accounting_output / "response_manifest.sha256").read_text().split()[0] ==
                sha256_file(accounting_output / "response_manifest.json"),
                "manifest output hashes and manifest sidecar verify")
    audit.check(len(json.loads(e0["selected_mask"])) == 98
                and manifest["inputs"]["layout"]["sha256"] == sha256_file(custom_layout)
                and manifest["inputs"]["readable_mask"]["sha256"] == sha256_file(custom_mask)
                and manifest["transport_sha256"] == hashlib.sha256(json.dumps(
                    response_value["transport"], sort_keys=True, separators=(",", ":")).encode()).hexdigest(),
                "selection mask width and layout/mask/transport identities present")

    replay_output = args.work_dir / "accounting-replay"
    replay = run_cli(args, accounting_steps, accounting_events, accounting_config,
                     custom_layout, LAYOUT98_CONFIG, custom_mask, source_config, replay_output)
    parse_success(replay)
    for name in ("response_events.csv", "response_cells.csv", "response_manifest.json"):
        audit.check((accounting_output / name).read_bytes() == (replay_output / name).read_bytes(),
                    f"same input/seed replay is byte-identical: {name}")

    reordered_steps = args.work_dir / "fixtures/reordered_steps.csv"
    reordered_events = args.work_dir / "fixtures/reordered_events.csv"
    new_order = [2, 0, 4, 3, 1]
    write_csv(reordered_steps, STEP_COLUMNS, [row for index in new_order for row in steps[index]])
    write_csv(reordered_events, EVENT_COLUMNS, [events[index] for index in new_order])
    reordered_output = args.work_dir / "accounting-reordered"
    parse_success(run_cli(args, reordered_steps, reordered_events, accounting_config,
                          custom_layout, LAYOUT98_CONFIG, custom_mask, source_config, reordered_output))
    for name in ("response_events.csv", "response_cells.csv"):
        audit.check((accounting_output / name).read_bytes() == (reordered_output / name).read_bytes(),
                    f"event order and random streams are isolated: {name}")
    changed_diffusion_value = dict(response_value, diffusion_seed=int(response_value["diffusion_seed"]) + 1)
    changed_diffusion = args.work_dir / "fixtures/changed-diffusion.json"
    write_json(changed_diffusion, changed_diffusion_value)
    changed_diffusion_output = args.work_dir / "changed-diffusion"
    parse_success(run_cli(args, accounting_steps, accounting_events, changed_diffusion,
                          custom_layout, LAYOUT98_CONFIG, custom_mask, source_config,
                          changed_diffusion_output))
    diffusion_rows = {int(row["event_id"]): row for row in read_csv(changed_diffusion_output / "response_events.csv")}
    audit.check(all(row["selected_mask"] == diffusion_rows[key]["selected_mask"]
                    and row["noise_sum"] == diffusion_rows[key]["noise_sum"]
                    for key, row in by_id.items()),
                "diffusion seed does not change independent ENC draws or truth masks")
    changed_enc_value = dict(response_value, enc_seed=int(response_value["enc_seed"]) + 1)
    changed_enc = args.work_dir / "fixtures/changed-enc.json"
    write_json(changed_enc, changed_enc_value)
    changed_enc_output = args.work_dir / "changed-enc"
    parse_success(run_cli(args, accounting_steps, accounting_events, changed_enc,
                          custom_layout, LAYOUT98_CONFIG, custom_mask, source_config,
                          changed_enc_output))
    enc_rows = {int(row["event_id"]): row for row in read_csv(changed_enc_output / "response_events.csv")}
    audit.check(all(row["selected_mask"] == enc_rows[key]["selected_mask"]
                    and row["actual_selected_e"] == enc_rows[key]["actual_selected_e"]
                    and row["actual_outside_e"] == enc_rows[key]["actual_outside_e"]
                    for key, row in by_id.items())
                and e0["noise_sum"] != enc_rows[0]["noise_sum"],
                "ENC seed changes noise only, preserving allocations and masks")

    # Invalid inputs are rejected before any successful response manifest is accepted.
    negative = args.work_dir / "negative"
    missing_steps = args.work_dir / "fixtures/missing-drift_steps.csv"
    missing_rows = [dict(row) for row in read_csv(accounting_steps)]
    for row in missing_rows:
        del row["drift_cm"]
    write_csv(missing_steps, [name for name in STEP_COLUMNS if name != "drift_cm"], missing_rows)
    rejected = run_cli(args, missing_steps, accounting_events, accounting_config,
                       custom_layout, LAYOUT98_CONFIG, custom_mask, source_config, negative / "missing-column")
    audit.reject(rejected, "CSV schema mismatch", "missing drift_cm column")

    bad_hash = run_cli(args, accounting_steps, accounting_events, accounting_config,
                       custom_layout, LAYOUT98_CONFIG, custom_mask, source_config,
                       negative / "bad-hash", expected_steps_hash="0" * 64)
    audit.reject(bad_hash, "run_steps content hash mismatch", "bad expected run_steps hash")

    bad_mask = run_cli(args, accounting_steps, accounting_events, accounting_config,
                       custom_layout, LAYOUT98_CONFIG, MASK98, source_config, negative / "bad-mask")
    audit.reject(bad_mask, "layout and explicit mask identity mismatch", "layout/mask mismatch")

    duplicate_steps = args.work_dir / "fixtures/duplicate_steps.csv"
    duplicate_rows = read_csv(accounting_steps)
    duplicate_rows.append(duplicate_rows[0])
    write_csv(duplicate_steps, STEP_COLUMNS, duplicate_rows)
    duplicate = run_cli(args, duplicate_steps, accounting_events, accounting_config,
                        custom_layout, LAYOUT98_CONFIG, custom_mask, source_config, negative / "duplicate")
    audit.reject(duplicate, "fully duplicated run_steps row", "duplicate step rejected")

    duplicate_events = args.work_dir / "fixtures/duplicate_events.csv"
    duplicate_event_rows = read_csv(accounting_events)
    duplicate_event_rows.append(duplicate_event_rows[0])
    write_csv(duplicate_events, EVENT_COLUMNS, duplicate_event_rows)
    duplicate_event = run_cli(args, accounting_steps, duplicate_events, accounting_config,
                              custom_layout, LAYOUT98_CONFIG, custom_mask, source_config,
                              negative / "duplicate-event")
    audit.reject(duplicate_event, "duplicate or ambiguous eventID", "duplicate event rejected")

    bad_energy_events = args.work_dir / "fixtures/bad-energy_events.csv"
    bad_energy_rows = read_csv(accounting_events)
    target = next(row for row in bad_energy_rows if row["eventID"] == "0")
    target["edep_total_keV"] = repr(float(target["edep_total_keV"]) + 10.0)
    write_csv(bad_energy_events, EVENT_COLUMNS, bad_energy_rows)
    bad_energy = run_cli(args, accounting_steps, bad_energy_events, accounting_config,
                         custom_layout, LAYOUT98_CONFIG, custom_mask, source_config,
                         negative / "bad-energy")
    audit.reject(bad_energy, "edep total does not match", "event energy mismatch")

    zero_attachment_value = dict(response_value, attachment_mode="zero")
    zero_attachment = args.work_dir / "fixtures/zero-attachment.json"
    write_json(zero_attachment, zero_attachment_value)
    bad_attachment = run_cli(args, accounting_steps, accounting_events, zero_attachment,
                             custom_layout, LAYOUT98_CONFIG, custom_mask, source_config,
                             negative / "bad-attachment")
    audit.reject(bad_attachment, "attachment_mode=zero requires", "zero attachment mismatch")

    nonsynthetic_value = dict(response_value, synthetic=False)
    nonsynthetic = args.work_dir / "fixtures/nonsynthetic.json"
    write_json(nonsynthetic, nonsynthetic_value)
    nonsynthetic_result = run_cli(args, accounting_steps, accounting_events, nonsynthetic,
                                  custom_layout, LAYOUT98_CONFIG, custom_mask, source_config,
                                  negative / "nonsynthetic")
    audit.reject(nonsynthetic_result, "synthetic=True", "non-synthetic response config")

    bad_drift_steps = args.work_dir / "fixtures/bad-drift_steps.csv"
    bad_drift_rows = read_csv(accounting_steps)
    bad_drift_rows[0]["drift_cm"] = "-1"
    write_csv(bad_drift_steps, STEP_COLUMNS, bad_drift_rows)
    bad_drift = run_cli(args, bad_drift_steps, accounting_events, accounting_config,
                        custom_layout, LAYOUT98_CONFIG, custom_mask, source_config,
                        negative / "bad-drift")
    audit.reject(bad_drift, "drift_cm must be nonnegative", "negative drift")

    empty_steps = args.work_dir / "fixtures/empty_steps.csv"
    empty_events = args.work_dir / "fixtures/empty_events.csv"
    write_csv(empty_steps, STEP_COLUMNS, [])
    write_csv(empty_events, EVENT_COLUMNS, [])
    empty_output = args.work_dir / "empty-response"
    empty_summary = parse_success(run_cli(
        args, empty_steps, empty_events, accounting_config, custom_layout,
        LAYOUT98_CONFIG, custom_mask, source_config, empty_output))
    audit.check(empty_summary["counts"]["requested_events"] == 0
                and empty_summary["counts"]["completed_events"] == 0
                and len(read_csv(empty_output / "response_events.csv")) == 0,
                "empty CSV run has explicit zero counts and no fabricated event")

    # Existing S3-1 diagnostic event, no new Geant4 events.
    s3_steps = args.s3_1_dir / "source_steps.csv"
    s3_events = args.s3_1_dir / "source_events.csv"
    s3_output = args.work_dir / "s3-1-response"
    s3_summary = parse_success(run_cli(
        args, s3_steps, s3_events, RESPONSE_AR, args.array98_layout,
        LAYOUT98_CONFIG, MASK98, args.s3_1_dir / "source.json", s3_output,
        source_run_id="s3-1-cathode-hemisphere-5ywPeA"))
    s3_event = read_csv(s3_output / "response_events.csv")[0]
    s3_cells = read_csv(s3_output / "response_cells.csv")
    audit.check(s3_summary["counts"]["primary_total"] == 3453
                and s3_summary["counts"]["surviving_total"] == 3453
                and s3_summary["counts"]["attachment_loss"] == 0,
                "S3-1 primary/surviving totals preserved")
    audit.check(s3_event["status"] == "OK" and s3_event["hit_count"] == "15"
                and float(s3_event["edep_total_keV"]) == 100.0
                and math.isclose(float(s3_event["niel_total_keV"]), 9.06596)
                and math.isclose(float(s3_event["eion_total_keV"]), 90.934),
                "S3-1 energy ledger and 15 steps")
    audit.check(float(s3_event["actual_selected_e"]) == 3453
                and float(s3_event["actual_outside_e"]) == 0
                and float(s3_event["actual_conservation_error_e"]) == 0
                and float(s3_event["qhat0"]) == 3453
                and float(s3_event["Ehat0_keV"]) == 91.1592,
                "S3-1 cell+outside and Ehat0 conservation")
    audit.check(s3_event["M"] == "2" and len(s3_cells) == 2
                and math.fsum(float(row["enc0_e"]) for row in s3_cells) == 3453
                and s3_cells[0]["qbar_e"] != s3_cells[1]["qbar_e"],
                "S3-1 sparse non-equal cell response and paired allocation")
    audit.check(json.loads(s3_event["fractions_of_primary"])["expected_selected"] >= 0.9999
                and int(s3_event["candidate_cell_evaluations"]) == 98 * 15,
                "S3-1 full-primary region target and all-cell evaluation count")
    s3_manifest = json.loads((s3_output / "response_manifest.json").read_text())
    audit.check(s3_manifest["source_run_id"] == "s3-1-cathode-hemisphere-5ywPeA"
                and s3_manifest["inputs"]["source_response_field_relation"] ==
                "SYNTHETIC_RESPONSE_TRANSPORT_NOT_SOURCE_FIELD_REPLAY"
                and s3_manifest["source_geant4_manifest_status"] == "OPEN_NOT_CONSUMED",
                "S3-1 run identity, field distinction and open G4 manifest")
    s3_replay_output = args.work_dir / "s3-1-replay"
    parse_success(run_cli(args, s3_steps, s3_events, RESPONSE_AR, args.array98_layout,
                          LAYOUT98_CONFIG, MASK98, args.s3_1_dir / "source.json", s3_replay_output,
                          source_run_id="s3-1-cathode-hemisphere-5ywPeA"))
    for name in ("response_events.csv", "response_cells.csv", "response_manifest.json"):
        audit.check((s3_output / name).read_bytes() == (s3_replay_output / name).read_bytes(),
                    f"S3-1 byte-identical replay: {name}")
    audit.row("s3_1", "M", int(s3_event["M"]), 2)
    audit.row("s3_1", "qhat0_e", float(s3_event["qhat0"]), 3453)
    audit.row("s3_1", "Ehat0_keV", float(s3_event["Ehat0_keV"]), 91.1592)
    audit.row("s3_1", "expected_selected_fraction",
              json.loads(s3_event["fractions_of_primary"])["expected_selected"])

    # Two synthetic steps on the full large layout; no candidate pruning or full production.
    large_layout_value = json.loads(args.large_layout.read_text())
    def nearest_cell(x, y):
        return min(large_layout_value["cells"], key=lambda cell: (
            (cell["center_mm"][0] - x)**2 + (cell["center_mm"][1] - y)**2))
    large_a = nearest_cell(0, 0)
    large_b = nearest_cell(300, 0)
    large_steps_rows = [step(0, *large_a["center_mm"], 600),
                        step(0, *large_b["center_mm"], 400)]
    large_event = event(0, large_steps_rows)
    large_steps = args.work_dir / "fixtures/large_steps.csv"
    large_events = args.work_dir / "fixtures/large_events.csv"
    write_csv(large_steps, STEP_COLUMNS, large_steps_rows)
    write_csv(large_events, EVENT_COLUMNS, [large_event])
    large_output = args.work_dir / "large-response"
    large_summary = parse_success(run_cli(
        args, large_steps, large_events, RESPONSE_AR, args.large_layout,
        LARGE_CONFIG, LARGE_MASK, source_config, large_output))
    large_event_row = read_csv(large_output / "response_events.csv")[0]
    large_cell_rows = read_csv(large_output / "response_cells.csv")
    audit.check(large_event_row["status"] == "OK" and large_event_row["M"] == "2"
                and float(large_event_row["qhat0"]) == 1000
                and float(large_event_row["Ehat0_keV"]) == 26.4,
                "large two-step response and Ehat")
    audit.check(int(large_event_row["candidate_cell_evaluations"]) == 2 * 9271
                and int(large_event_row["integration_evaluations"]) > 0
                and float(large_event_row["actual_conservation_error_e"]) == 0
                and float(large_event_row["actual_selected_e"]) == 1000
                and float(large_event_row["actual_outside_e"]) == 0,
                "large all-cell probability and exact conservation")
    large_manifest = json.loads((large_output / "response_manifest.json").read_text())
    audit.check(large_manifest["candidate_rule"] == "NONE; every layout cell is integrated for every input step"
                and len(large_cell_rows) == 2,
                "large run has no silent candidate pruning and only two sparse outputs")
    audit.row("large", "wall_seconds", large_summary["wall_seconds"])
    audit.row("large", "candidate_cell_evaluations",
              int(large_event_row["candidate_cell_evaluations"]), 2 * 9271)
    audit.row("large", "integration_evaluations", int(large_event_row["integration_evaluations"]))
    audit.row("large", "qhat0_e", float(large_event_row["qhat0"]), 1000)

    with (args.work_dir / "validation-summary.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["category", "metric", "observed", "expected"],
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(audit.rows)
    result = {
        "schema": "s4-2b-offline-response-validation-v1",
        "status": "PASS",
        "stage_status": "PENDING_INDEPENDENT_KIMI_REVIEW",
        "checks": audit.checks,
        "negative_cases": 9,
        "scope": "synthetic transport, existing S3-1 diagnostic CSV and two large-layout synthetic steps only",
        "accounting": {
            "counts": counts,
            "status_by_event": {str(key): by_id[key]["status"] for key in sorted(by_id)},
            "replay_byte_identical": True,
            "event_order_isolated": True,
        },
        "s3_1": {
            "source_dir": str(args.s3_1_dir),
            "manifest_sha256": sha256_file(s3_output / "response_manifest.json"),
            "events_sha256": sha256_file(s3_output / "response_events.csv"),
            "cells_sha256": sha256_file(s3_output / "response_cells.csv"),
            "M": int(s3_event["M"]), "qhat0": float(s3_event["qhat0"]),
            "Ehat0_keV": float(s3_event["Ehat0_keV"]),
            "expected_selected_fraction": json.loads(s3_event["fractions_of_primary"])["expected_selected"],
            "replay_byte_identical": True,
        },
        "large": {
            "wall_seconds": large_summary["wall_seconds"],
            "candidate_cell_evaluations": int(large_event_row["candidate_cell_evaluations"]),
            "integration_evaluations": int(large_event_row["integration_evaluations"]),
            "candidate_pruning": False,
            "full_physical_sample": False,
            "M": int(large_event_row["M"]),
            "qhat0": float(large_event_row["qhat0"]),
        },
        "environment": {
            "python": sys.executable, "python_version": platform.python_version(),
            "numpy": np.__version__, "scipy": scipy.__version__, "platform": platform.platform(),
        },
        "code_revision_at_test": subprocess.check_output(["git", "rev-parse", "HEAD"],
                                                         cwd=ROOT, text=True).strip(),
        "new_geant4_events": 0,
        "real_transport_consumed": False,
        "real_hardware_mask_or_complete_G4_manifest_claimed": False,
        "metrics": audit.rows,
    }
    (args.work_dir / "validation.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({
        "status": "PASS", "checks": audit.checks,
        "negative_cases": 9,
        "s3_1_M": int(s3_event["M"]), "s3_1_qhat0": float(s3_event["qhat0"]),
        "large_wall_seconds": large_summary["wall_seconds"],
        "large_candidate_cell_evaluations": int(large_event_row["candidate_cell_evaluations"]),
        "work_dir": str(args.work_dir),
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
