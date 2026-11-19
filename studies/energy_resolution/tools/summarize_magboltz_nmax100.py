#!/usr/bin/env python3
"""Extract complete NMAX=100 runs and compare with approved NMAX=10 baselines."""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import math
import re
import subprocess
import sys
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
EXTRACTOR = ROOT / "studies/energy_resolution/tools/extract_magboltz.py"
EXPECTED_SOURCE = "efa3244aa7c033872864997ee005b50d3732a59080e3957d13be9bf6d9569cbc"
EXPECTED_BINARY = "4ab883f7cdd44acb032495f56ed274f33c4031ef68a816cb20931efad2f5117a"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-root", type=Path, required=True)
    ap.add_argument("--ar-baseline", type=Path, required=True)
    ap.add_argument("--xe-baseline", type=Path, required=True)
    args = ap.parse_args()
    root = args.run_root
    rows = []
    for key, point_dir, baseline_path in [
        ("Ar", root / "Ar/Ar-1bar-200Vcm", args.ar_baseline),
        ("Xe", root / "Xe/Xe-10bar-75Vcm", args.xe_baseline),
    ]:
        manifest = json.loads((point_dir / "manifest.json").read_text())
        result = subprocess.run(
            [sys.executable, str(EXTRACTOR), "--point-dir", str(point_dir),
             "--conditions", str(point_dir.parent / "conditions.json")],
            text=True, capture_output=True, check=False,
        )
        if result.returncode != 0:
            raise RuntimeError(f"{key}: extraction rejected: {result.stderr}")
        extracted = json.loads((point_dir / "transport_extract.json").read_text())
        assert extracted["status"] == "EXTRACTED_FOR_REVIEW"
        assert manifest["status"] == "RUN_COMPLETE" and manifest["returncode"] == 0
        assert manifest["nmax"] == 100 and manifest["real_collisions"] == 4000000000
        assert manifest["source_sha256"] == EXPECTED_SOURCE
        assert manifest["binary_sha256"] == EXPECTED_BINARY
        assert hashlib.sha256((point_dir / "stdout.log").read_bytes()).hexdigest() == manifest["stdout_sha256"]
        assert manifest["systematic_last_bin_under_500"] is True
        baseline = json.loads(baseline_path.read_text())
        current = extracted["converted"]
        old = baseline["converted"]
        stdout = (point_dir / "stdout.log").read_text(errors="replace")
        integration = re.search(r"INTEGRATION FROM 0\.0 TO\s+([0-9.]+) EV", stdout)
        input_metadata = json.loads((point_dir / "input_metadata.json").read_text())
        row = {
            "point": key,
            "run_dir": str(point_dir),
            "input": input_metadata,
            "source_sha256": manifest["source_sha256"],
            "binary_sha256": manifest["binary_sha256"],
            "started_utc": manifest["started_utc"],
            "finished_utc": manifest["finished_utc"],
            "stderr_sha256": manifest["stderr_sha256"],
            "nmax": manifest["nmax"],
            "real_collisions": manifest["real_collisions"],
            "wall_seconds": manifest["wall_seconds"],
            "user_cpu_seconds": manifest["user_cpu_seconds"],
            "system_cpu_seconds": manifest["system_cpu_seconds"],
            "returncode": manifest["returncode"],
            "status": manifest["status"],
            "stdout_sha256": manifest["stdout_sha256"],
            "actual_EFINAL_eV": None if integration is None else float(integration.group(1)),
            "final_energy_bin_collisions": manifest["final_energy_bin_collisions"],
            "vd_cm_per_us": current["vd_cm_per_us"],
            "vd_error_percent": current["vd_error_percent"],
            "DIFTR_cm2_per_s": extracted["raw"]["DIFTR_cm2_per_s"],
            "DIFTR_error_percent": current["DIFTR_error_percent"],
            "DIFLN_cm2_per_s": extracted["raw"]["DIFLN_cm2_per_s"],
            "DIFLN_error_percent": current["DIFLN_error_percent"],
            "CT_mm_per_sqrt_cm": current["CT_mm_per_sqrt_cm"],
            "CT_error_percent": current["CT_error_percent"],
            "CL_mm_per_sqrt_cm": current["CL_mm_per_sqrt_cm"],
            "CL_error_percent": current["CL_error_percent"],
            "NMAX100_to_NMAX10": {
                "vd": current["vd_cm_per_us"] / old["vd_cm_per_us"],
                "DIFTR": extracted["raw"]["DIFTR_cm2_per_s"] / baseline["raw"]["DIFTR_cm2_per_s"],
                "DIFLN": extracted["raw"]["DIFLN_cm2_per_s"] / baseline["raw"]["DIFLN_cm2_per_s"],
                "CT": current["CT_mm_per_sqrt_cm"] / old["CT_mm_per_sqrt_cm"],
                "CL": current["CL_mm_per_sqrt_cm"] / old["CL_mm_per_sqrt_cm"],
                "vd_error": current["vd_error_percent"] / old["vd_error_percent"],
                "DIFTR_error": current["DIFTR_error_percent"] / old["DIFTR_error_percent"],
                "DIFLN_error": current["DIFLN_error_percent"] / old["DIFLN_error_percent"],
                "CT_error": current["CT_error_percent"] / old["CT_error_percent"],
                "CL_error": current["CL_error_percent"] / old["CL_error_percent"],
            },
            "baseline_NMAX10": {"run_dir": str(baseline_path.parent), "converted": old, "raw": baseline["raw"]},
            "precision_proposal": {
                "vd_within_0p2_percent": current["vd_error_percent"] <= 0.2,
                "CT_within_1_percent": current["CT_error_percent"] <= 1.0,
                "CL_within_1_percent": current["CL_error_percent"] <= 1.0,
            },
        }
        row["meets_precision_proposal"] = all(row["precision_proposal"].values())
        rows.append(row)
    started = min(datetime.fromisoformat(json.loads((Path(r["run_dir"]) / "manifest.json").read_text())["started_utc"]) for r in rows)
    finished = max(datetime.fromisoformat(json.loads((Path(r["run_dir"]) / "manifest.json").read_text())["finished_utc"]) for r in rows)
    result = {
        "schema": "s1-magboltz-nmax100-v1",
        "points": rows,
        "sqrt_N_error_scaling_reference": 1.0 / math.sqrt(10.0),
        "error_scaling_note": "1/sqrt(N) is only a reference. Same-seed NMAX increase is not an independent statistical sample and can change integration grids and acceptance.",
        "parallel_wall_seconds": (finished - started).total_seconds(),
        "sum_job_wall_seconds": sum(r["wall_seconds"] for r in rows),
        "sum_user_cpu_seconds": sum(r["user_cpu_seconds"] for r in rows),
        "sum_system_cpu_seconds": sum(r["system_cpu_seconds"] for r in rows),
        "started_utc": started.isoformat(),
        "finished_utc": finished.isoformat(),
        "all_meet_precision_proposal": all(r["meets_precision_proposal"] for r in rows),
        "full_12_points_started": False,
        "independent_seed_variation": False,
        "repeat_is_independent_sample": False,
    }
    (root / "nmax100-results.json").write_text(json.dumps(result, indent=2) + "\n")
    fields = [
        "point", "nmax", "real_collisions", "wall_seconds", "user_cpu_seconds", "system_cpu_seconds",
        "vd_cm_per_us", "vd_error_percent", "DIFTR_cm2_per_s", "DIFTR_error_percent",
        "DIFLN_cm2_per_s", "DIFLN_error_percent", "CT_mm_per_sqrt_cm", "CT_error_percent",
        "CL_mm_per_sqrt_cm", "CL_error_percent", "actual_EFINAL_eV", "final_energy_bin_collisions",
        "meets_precision_proposal",
    ]
    with (root / "nmax100-summary.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row[k] for k in fields})
    print(json.dumps({"status": "PASS", "points": len(rows), "parallel_wall_seconds": result["parallel_wall_seconds"], "all_meet_precision_proposal": result["all_meet_precision_proposal"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
