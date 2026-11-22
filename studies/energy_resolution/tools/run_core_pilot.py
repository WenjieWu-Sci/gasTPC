#!/usr/bin/env python3
"""Run the authorized six-point, 50-event ideal S5 core pilot deposits."""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[3]
POINTS = [
    {"id": "A-lab-alpha-5486", "geometry": "lab", "particle": "alpha", "energy_keV": 5486.0,
     "source_mode": "cathode_hemisphere", "random_seed": 51011, "ionization_seed": 61011},
    {"id": "B-large-alpha-5486", "geometry": "large", "particle": "alpha", "energy_keV": 5486.0,
     "source_mode": "cathode_hemisphere", "random_seed": 51021, "ionization_seed": 61021},
    {"id": "C-large-electron-2457p8", "geometry": "large", "particle": "e-", "energy_keV": 2457.8,
     "source_mode": "cathode_hemisphere", "random_seed": 51031, "ionization_seed": 61031},
    {"id": "D-large-electron-2997p9", "geometry": "large", "particle": "e-", "energy_keV": 2997.9,
     "source_mode": "cathode_hemisphere", "random_seed": 51041, "ionization_seed": 61041},
    {"id": "E-large-bb0nu-Xe136", "geometry": "large", "particle": "e-", "energy_keV": 2457.8,
     "source_mode": "bb0nu", "bb_isotope": "Xe136", "random_seed": 51051, "ionization_seed": 61051},
    {"id": "F-large-bb0nu-Se82", "geometry": "large", "particle": "e-", "energy_keV": 2997.9,
     "source_mode": "bb0nu", "bb_isotope": "Se82", "random_seed": 51061, "ionization_seed": 61061},
]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run_point(point, args):
    directory = args.output_root / point["id"]
    directory.mkdir(parents=True, exist_ok=False)
    active_cm = 13.0 if point["geometry"] == "lab" else 160.0
    config = {
        "geometry_mode": "builtin", "gas": args.gas, "gas_pressure_bar": args.pressure_bar,
        "tpc_radius_cm": point.get("tpc_radius_cm", 10.0 if point["geometry"] == "lab" else 60.0),
        "tpc_length_cm": active_cm + 0.2,
        "anode_thickness_cm": 0.1, "cathode_thickness_cm": 0.1,
        "output_file": str(directory / "deposit"), "record_steps": True,
        "particle": point["particle"], "energy_keV": point["energy_keV"],
        "gun_pos_x_cm": 0.0, "gun_pos_y_cm": 0.0, "gun_pos_z_cm": 0.0,
        "gun_dir_x": 0.0, "gun_dir_y": 0.0, "gun_dir_z": 1.0,
        "field_strength_V_per_cm": 0.0,
        "random_seed": point["random_seed"], "ionization_seed": point["ionization_seed"],
        "source_mode": point["source_mode"], "source_epsilon_mm": 1.0,
    }
    if point.get("retain_out_of_domain_deposits"):
        config["retain_out_of_domain_deposits"] = True
    if "bb_isotope" in point:
        config["bb_isotope"] = point["bb_isotope"]
    if point["source_mode"] == "cathode_bore_alpha":
        for key in ("gun_pos_x_cm","gun_pos_y_cm","source_gap_mm","source_disk_diameter_mm",
                    "slit_hole_diameter_mm","slit_tilt_deg","slit_tilt_azimuth_deg"):
            config[key] = point[key]
    config_path = directory / "config.json"
    config_path.write_text(json.dumps(config, indent=2) + "\n")
    macro_path = directory / "run.mac"
    macro_path.write_text(f"/run/beamOn {args.events}\n")
    started = time.perf_counter()
    result = {"point_id": point["id"], "requested_events": args.events,
              "config": config, "config_sha256": sha256(config_path),
              "macro_sha256": sha256(macro_path), "status": "INCOMPLETE"}
    try:
        with (directory / "stdout.log").open("w") as stdout, (directory / "stderr.log").open("w") as stderr:
            completed = subprocess.run(
                [str(args.executable), "--config", str(config_path), str(macro_path)],
                cwd=directory, stdout=stdout, stderr=stderr, timeout=args.timeout, check=False)
        result["returncode"] = completed.returncode
        result["timeout"] = False
    except subprocess.TimeoutExpired:
        result["returncode"] = None
        result["timeout"] = True
    result["wall_seconds"] = time.perf_counter() - started
    steps = directory / "deposit_steps.csv"
    events = directory / "deposit_events.csv"
    result["completed_events"] = 0
    if events.exists():
        with events.open(newline="") as stream:
            result["completed_events"] = sum(1 for _ in csv.DictReader(stream))
    if result.get("returncode") == 0 and result["completed_events"] == args.events and steps.exists():
        result["status"] = "COMPLETE"
    for name in ("deposit_steps.csv", "deposit_events.csv", "deposit_summary.csv", "deposit_primaries.csv",
                 "deposit_bb_candidates.csv", "deposit_entry.csv", "stdout.log", "stderr.log"):
        path = directory / name
        if path.exists():
            result.setdefault("output_sha256", {})[name] = sha256(path)
    (directory / "manifest.json").write_text(json.dumps(result, indent=2) + "\n")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--events", type=int, default=50)
    parser.add_argument("--pressure-bar", type=float, default=1.0)
    parser.add_argument("--gas", choices=("Ar", "Xe"), default="Ar",
                        help="Xe uses only the two 10-bar double-electron points at 75 V/cm")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--timeout", type=int, default=3600)
    parser.add_argument("--executable", type=Path, default=ROOT / "build/gasTPC")
    args = parser.parse_args()
    if args.events != 50 or not 1 <= args.jobs <= 2 or args.pressure_bar not in {1.0, 10.0}:
        raise ValueError("pilot requires 50 events/point, jobs=1 or 2 and pressure 1 or 10 bar")
    if args.gas == "Xe" and args.pressure_bar != 10.0:
        raise ValueError("the Xe pilot requires 10 bar")
    points = [p for p in POINTS if p["source_mode"] == "bb0nu"] if args.gas == "Xe" else POINTS
    if args.output_root.exists():
        raise ValueError("output-root must be a new directory")
    if not args.executable.is_file():
        raise ValueError("gasTPC executable not found")
    args.output_root.mkdir(parents=True)
    started = time.perf_counter()
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as executor:
        futures = [executor.submit(run_point, point, args) for point in points]
        for future in concurrent.futures.as_completed(futures):
            result = future.result()
            results.append(result)
            print(json.dumps({"point_id": result["point_id"], "status": result["status"],
                              "completed_events": result["completed_events"],
                              "wall_seconds": result["wall_seconds"]}), flush=True)
    results.sort(key=lambda result: result["point_id"])
    manifest = {
        "schema": "s5-core-pilot-deposits-v1", "ideal_pilot": True,
        "requested_events_per_point": args.events, "points": results,
        "complete_points": sum(result["status"] == "COMPLETE" for result in results),
        "wall_seconds": time.perf_counter() - started,
        "macroscopic_field_enabled": False,
        "transport_field_applied_offline_V_per_cm": 75.0 if args.gas == "Xe" else 200.0,
        "gas": args.gas, "pressure_bar_absolute": args.pressure_bar,
        "geant4_executable": str(args.executable),
        "geant4_executable_sha256": sha256(args.executable),
    }
    (args.output_root / "deposits-manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({"status": "DEPOSITS_DONE", "complete_points": manifest["complete_points"],
                      "wall_seconds": manifest["wall_seconds"], "output_root": str(args.output_root)}))
    return 0 if manifest["complete_points"] == len(points) else 2


if __name__ == "__main__":
    raise SystemExit(main())
