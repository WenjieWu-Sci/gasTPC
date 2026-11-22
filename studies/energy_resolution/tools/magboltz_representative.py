#!/usr/bin/env python3
"""Prepare and optionally run two bounded Magboltz 11.21 representative points.

No shell/interactive input is used. The official source and executable are read-only.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import resource
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
DEFAULT_BINARY = Path("/home/wuwenjie/software/magboltz/11.21/bin/magboltz-11.21")
DEFAULT_SOURCE = Path("/home/wuwenjie/software/magboltz/11.21/source/magboltz-11.21.f")
SOURCE_URL = "https://magboltz.web.cern.ch/magboltz-11.21.f"
USAGE_URL = "https://magboltz.web.cern.ch/magboltz/usage.html"
POINTS = {
    "Ar-1bar-200Vcm": {"gas": "Ar", "gas_id": 2, "pressure_bar": 1.0, "field_V_per_cm": 200.0},
    "Ar-10bar-200Vcm": {"gas": "Ar", "gas_id": 2, "pressure_bar": 10.0, "field_V_per_cm": 200.0},
    "Xe-10bar-75Vcm": {"gas": "Xe", "gas_id": 7, "pressure_bar": 10.0, "field_V_per_cm": 75.0},
}


for gas, gas_id in (("Ne", 5), ("Ar", 2), ("Xe", 7)):
    for pressure in (.5, 1., 2., 5., 10.):
        for field in (75., 75.*pressure):
            POINTS[f"{gas}-{pressure:g}bar-{field:g}Vcm"] = dict(
                gas=gas, gas_id=gas_id, pressure_bar=pressure, field_V_per_cm=field)

def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_if_same(path: Path, text: str) -> None:
    if path.exists() and path.read_text() != text:
        raise RuntimeError(f"refusing to overwrite different file: {path}")
    path.write_text(text)


def conditions() -> dict:
    ref = json.loads((ROOT / "studies/energy_resolution/config/reference_values.json").read_text())
    c = ref["constants"]
    temperature_K = 293.15
    z = 1.0
    pressure_conversion = c["bar_Pa"] / c["atmosphere_Pa"] * c["torrs_per_atmosphere"]
    rows = {}
    for name, point in POINTS.items():
        pressure_bar = point["pressure_bar"]
        field = point["field_V_per_cm"]
        pressure_pa = pressure_bar * c["bar_Pa"]
        n_per_cm3 = pressure_pa / (z * c["boltzmann_J_per_K"] * temperature_K) / 1e6
        rows[name] = {
            **point,
            "composition": "pure gas, mole fraction 1.0 = FRAC 100.0%",
            "Z": z,
            "temperature_K": temperature_K,
            "temperature_C": temperature_K - 273.15,
            "magnetic_field_kG": 0.0,
            "BTHETA_deg": 0.0,
            "IPEN": 0,
            "ITHRM": 1,
            "EFINAL_eV": 0.0,
            "pressure_Torr": pressure_bar * pressure_conversion,
            "N_ideal_per_cm3": n_per_cm3,
            "E_over_P_V_per_cm_bar": field / pressure_bar,
            "E_over_N_Td": field / n_per_cm3 / 1e-17,
            "NMAX": 10,
            "real_collisions": 10 * 40000000,
            "gas_database_revision": {"Ne": "2013", "Ar": "2014", "Xe": "2013"}[point["gas"]],
        }
    return {
        "schema": "s1-magboltz-representative-v1",
        "source": {"url": SOURCE_URL, "path": str(DEFAULT_SOURCE), "official_version": "11.21", "internal_header": "PROGRAM MAGBOLTZ 2 VERSION 11.20 NOVEMBER 2024 (observed discrepancy)"},
        "usage": {"url": USAGE_URL, "note": "Old web page shows a shorter first card; the actual 11.21 source READIN uses NGAS,NMAX,IPEN,ITHRM,EFINAL in free format."},
        "constants_source": "studies/energy_resolution/config/reference_values.json",
        "formulas": {
            "P_Torr": "P_bar*(100000/101325)*760",
            "N_cm^-3": "P_bar*100000/(Z*k_B*T)/1e6",
            "E_over_P": "E_V_per_cm/P_bar",
            "E_over_N_Td": "E_V_per_cm/N_cm^-3/1e-17",
            "temperature_C": "temperature_K-273.15",
            "real_collisions": "NMAX*40000000 (source SETUPT)",
        },
        "points": rows,
    }


def input_text(row: dict) -> str:
    zeros = "0 0 0 0 0"
    return (
        f"1 {row['NMAX']} {row['IPEN']} {row['ITHRM']} {row['EFINAL_eV']:.1f}\n"
        f"{row['gas_id']} {zeros}\n"
        f"100.0 {zeros} {row['temperature_C']:.12f} {row['pressure_Torr']:.12f}\n"
        f"{row['field_V_per_cm']:.12f} 0.0 0.0\n"
        "0 0 0 0 0.0\n"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--point", choices=sorted(POINTS), required=True)
    parser.add_argument("--binary", type=Path, default=DEFAULT_BINARY)
    parser.add_argument("--source", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--run", action="store_true", help="execute after writing and validating the input")
    parser.add_argument("--nmax", type=int, default=10, help="real collisions in units of 40 million; pure-gas minimum is 10")
    parser.add_argument("--efinal-eV", type=float, default=None, help="explicit upper electron-energy limit; default is source automatic range")
    parser.add_argument("--timeout", type=int, default=3600, help="per-point wall timeout in seconds")
    args = parser.parse_args()
    if args.timeout <= 0:
        parser.error("--timeout must be positive")
    if args.nmax < 10:
        parser.error("--nmax must be >= 10 for the pure Ar/Xe study")
    if args.efinal_eV is not None and (not __import__("math").isfinite(args.efinal_eV) or args.efinal_eV <= 0):
        parser.error("--efinal-eV must be finite and positive")
    if not args.binary.is_file() or not args.source.is_file():
        raise RuntimeError("authorized binary/source path is missing")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    all_conditions = conditions()
    row = dict(all_conditions["points"][args.point])
    row["NMAX"] = args.nmax
    row["real_collisions"] = args.nmax * 40000000
    if args.efinal_eV is not None:
        row["EFINAL_eV"] = args.efinal_eV
        row["EFINAL_selection"] = "explicit input override; automatic-range output must not be reused"
    all_conditions["points"][args.point] = row
    text = input_text(row)
    point_dir = args.output_dir / args.point
    point_dir.mkdir(exist_ok=True)
    write_if_same(args.output_dir / "conditions.json", json.dumps(all_conditions, indent=2) + "\n")
    write_if_same(point_dir / "input.txt", text)
    input_meta = {
        "point": args.point,
        "input_sha256": sha256(point_dir / "input.txt"),
        "input_cards": text.splitlines(),
        "source_sha256": sha256(args.source),
        "binary_sha256": sha256(args.binary),
        "source_path": str(args.source),
        "binary_path": str(args.binary),
        "condition": row,
    }
    write_if_same(point_dir / "input_metadata.json", json.dumps(input_meta, indent=2) + "\n")
    if not args.run:
        print(f"PREPARED {args.point}: {point_dir / 'input.txt'}")
        return 0

    stdout_path = point_dir / "stdout.log"
    stderr_path = point_dir / "stderr.log"
    if stdout_path.exists() or stderr_path.exists():
        raise RuntimeError("refusing to overwrite run logs; use a new run directory")
    started = datetime.now(timezone.utc)
    t0 = time.perf_counter()
    usage0 = resource.getrusage(resource.RUSAGE_CHILDREN)
    result = None
    error = None
    try:
        with (point_dir / "input.txt").open() as stdin, stdout_path.open("w") as stdout, stderr_path.open("w") as stderr:
            result = subprocess.run(
                [str(args.binary)], cwd=point_dir, stdin=stdin, stdout=stdout, stderr=stderr,
                timeout=args.timeout, check=False,
            )
    except subprocess.TimeoutExpired as exc:
        error = f"TIMEOUT after {args.timeout} s: {exc}"
    except Exception as exc:  # preserve failed startup evidence
        error = f"{type(exc).__name__}: {exc}"
    wall = time.perf_counter() - t0
    usage1 = resource.getrusage(resource.RUSAGE_CHILDREN)
    output = stdout_path.read_text(errors="replace") if stdout_path.exists() else ""
    markers = ["Z DRIFT VELOCITY", "TRANSVERSE DIFFUSION", "LONGITUDINAL DIFFUSION", "NUMBER OF REAL COLLISIONS", "NUMBER OF COLLISIONS IN FINAL ENERGY BIN"]
    present = {marker: marker in output for marker in markers}
    final_bin = None
    for line in output.splitlines():
        if "NUMBER OF COLLISIONS IN FINAL ENERGY BIN" in line:
            try:
                final_bin = float(line.split("=", 1)[1])
            except (ValueError, IndexError):
                pass
    complete = result is not None and result.returncode == 0 and all(present.values())
    manifest = {
        "point": args.point,
        "started_utc": started.isoformat(),
        "finished_utc": datetime.now(timezone.utc).isoformat(),
        "command": [str(args.binary)],
        "stdin": str(point_dir / "input.txt"),
        "cwd": str(point_dir),
        "source_sha256": sha256(args.source),
        "binary_sha256": sha256(args.binary),
        "input_sha256": sha256(point_dir / "input.txt"),
        "returncode": None if result is None else result.returncode,
        "nmax": row["NMAX"],
        "real_collisions": row["real_collisions"],
        "error": error,
        "wall_seconds": wall,
        "user_cpu_seconds": usage1.ru_utime - usage0.ru_utime,
        "system_cpu_seconds": usage1.ru_stime - usage0.ru_stime,
        "stdout": str(stdout_path),
        "stderr": str(stderr_path),
        "stdout_sha256": sha256(stdout_path) if stdout_path.exists() else None,
        "stderr_sha256": sha256(stderr_path) if stderr_path.exists() else None,
        "markers": present,
        "final_energy_bin_collisions": final_bin,
        "status": "RUN_COMPLETE" if complete else "INCOMPLETE",
        "systematic_last_bin_under_500": None if final_bin is None else final_bin < 500,
    }
    (point_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({"point": args.point, "status": manifest["status"], "wall_seconds": wall, "returncode": manifest["returncode"], "final_energy_bin_collisions": final_bin}))
    return 0 if complete else 1


if __name__ == "__main__":
    raise SystemExit(main())
