#!/usr/bin/env python3
"""Extract and independently unit-check the thermal Magboltz text output."""
from __future__ import annotations
import argparse
import hashlib
import hmac
import json
import math
import re
import sys
from pathlib import Path


def require_complete_manifest(point_dir: Path, raw_path: Path) -> dict:
    """Reject any output whose recorded run did not complete with these exact bytes."""
    path = point_dir / "manifest.json"
    if not path.is_file():
        raise RuntimeError(f"missing required {path}; output is INCOMPLETE and must not be consumed")
    try:
        manifest = json.loads(path.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        raise RuntimeError(f"cannot parse required {path}: {exc}") from exc
    if manifest.get("status") != "RUN_COMPLETE":
        raise RuntimeError(f"manifest status {manifest.get('status')!r} != RUN_COMPLETE")
    if manifest.get("returncode") != 0:
        raise RuntimeError(f"manifest returncode {manifest.get('returncode')!r} != 0")
    recorded_stdout = manifest.get("stdout")
    if not isinstance(recorded_stdout, str) or Path(recorded_stdout).resolve() != raw_path.resolve():
        raise RuntimeError("manifest stdout path does not match point-dir/stdout.log")
    actual = hashlib.sha256(raw_path.read_bytes()).hexdigest()
    expected = manifest.get("stdout_sha256")
    if not isinstance(expected, str) or not hmac.compare_digest(actual, expected):
        raise RuntimeError("stdout SHA256 mismatch with manifest")
    return manifest


def number(text: str) -> float:
    return float(text.replace("D", "E").replace("d", "e"))


def find(pattern: str, text: str, label: str):
    match = re.search(pattern, text, re.MULTILINE)
    if not match:
        raise RuntimeError(f"missing {label}")
    return match


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--point-dir", type=Path, required=True)
    ap.add_argument("--conditions", type=Path, required=True)
    args = ap.parse_args()
    point_dir = args.point_dir
    point = point_dir.name
    raw_path = point_dir / "stdout.log"
    require_complete_manifest(point_dir, raw_path)
    raw = raw_path.read_text(errors="replace")
    conditions = json.loads(args.conditions.read_text())["points"][point]
    z = find(r"Z DRIFT VELOCITY\s*=\s*([0-9.+\-DEd]+)\s+MICRONS/NANOSECOND\s+\+\-\s*([0-9.+\-DEd]+)%", raw, "Z drift")
    tr = find(r"TRANSVERSE DIFFUSION\s*=\s*([0-9.+\-DEd]+)\s+\+\-\s*([0-9.+\-DEd]+)%.*?\n\s*=\s*([0-9.+\-DEd]+)\s+EV\..*?\n\s*=\s*([0-9.+\-DEd]+)\s+MICRONS/CENTIMETER\*\*0\.5\s+\+\-\s*([0-9.+\-DEd]+)%", raw, "transverse diffusion")
    lo = find(r"LONGITUDINAL DIFFUSION\s*=\s*([0-9.+\-DEd]+)\s+\+\-\s*([0-9.+\-DEd]+)%.*?\n\s*=\s*([0-9.+\-DEd]+)\s+EV\..*?\n\s*=\s*([0-9.+\-DEd]+)\s+MICRONS/CENTIMETER\*\*0\.5\s+\+\-\s*([0-9.+\-DEd]+)%", raw, "longitudinal diffusion")
    real = find(r"NUMBER OF REAL COLLISIONS\s*=\s*([0-9]+)", raw, "real collision count")
    null = find(r"NUMBER OF NULL COLLISIONS\s*=\s*([0-9]+)", raw, "null collision count")
    final = find(r"NUMBER OF COLLISIONS IN FINAL ENERGY BIN\s*=\s*([0-9.+\-DEd]+)", raw, "final energy bin")
    vd_microns_per_ns = number(z.group(1))
    vd_error_percent = number(z.group(2))
    vd_cm_per_us = vd_microns_per_ns * 0.1
    dtr, dtr_error, dtr_ev, ct_printed_microns, ct_error_printed = [number(x) for x in tr.groups()]
    dln, dln_error, dln_ev, cl_printed_microns, cl_error_printed = [number(x) for x in lo.groups()]
    ct_from_d = 10.0 * math.sqrt(2.0 * dtr / (vd_cm_per_us * 1e6))
    cl_from_d = 10.0 * math.sqrt(2.0 * dln / (vd_cm_per_us * 1e6))
    ct_error_independent = 0.5 * math.sqrt(dtr_error**2 + vd_error_percent**2)
    cl_error_independent = 0.5 * math.sqrt(dln_error**2 + vd_error_percent**2)
    source_n = 100.0 * 273.15 * conditions["pressure_Torr"] / (
        760.0 * (273.15 + conditions["temperature_C"]) * 100.0) * 2.6867805e19
    approved_n = conditions["N_ideal_per_cm3"]
    output = {
        "point": point,
        "condition": conditions,
        "source_output": str(raw_path),
        "source_output_sha256": __import__("hashlib").sha256(raw_path.read_bytes()).hexdigest(),
        "raw": {
            "Z_drift_microns_per_ns": vd_microns_per_ns,
            "Z_drift_error_percent": vd_error_percent,
            "DIFTR_cm2_per_s": dtr,
            "DIFTR_error_percent": dtr_error,
            "DIFLN_cm2_per_s": dln,
            "DIFLN_error_percent": dln_error,
            "transverse_printed_DTMN_microns_per_sqrt_cm": ct_printed_microns,
            "longitudinal_printed_DLMN_microns_per_sqrt_cm": cl_printed_microns,
            "transverse_printed_DTOFEV_eV": dtr_ev,
            "longitudinal_printed_DLOFEV_eV": dln_ev,
            "real_collisions": int(real.group(1)),
            "null_collisions": int(null.group(1)),
            "final_energy_bin_collisions": number(final.group(1)),
        },
        "converted": {
            "vd_cm_per_us": vd_cm_per_us,
            "CT_mm_per_sqrt_cm": ct_from_d,
            "CL_mm_per_sqrt_cm": cl_from_d,
            "vd_error_percent": vd_error_percent,
            "DIFTR_error_percent": dtr_error,
            "DIFLN_error_percent": dln_error,
            "CT_error_percent": ct_error_independent,
            "CL_error_percent": cl_error_independent,
        },
        "independent_checks": {
            "velocity_conversion": "1 micron/ns = 1e5 cm/s = 0.1 cm/us",
            "source_internal_N_cm3": source_n,
            "approved_ideal_N_cm3": approved_n,
            "source_to_approved_N_relative_difference": (source_n - approved_n) / approved_n,
            "source_N_formula": "100*273.15*Torr/(760*(273.15+TEMP_C)*100)*ALOSCH(2.6867805e19)",
            "CT_formula": "10*sqrt(2*DIFTR_cm2_s/(vd_cm_us*1e6))",
            "CL_formula": "10*sqrt(2*DIFLN_cm2_s/(vd_cm_us*1e6))",
            "CT_printed_to_mm": ct_printed_microns / 1000.0,
            "CL_printed_to_mm": cl_printed_microns / 1000.0,
            "CT_relative_difference": (ct_from_d - ct_printed_microns / 1000.0) / (ct_printed_microns / 1000.0),
            "CL_relative_difference": (cl_from_d - cl_printed_microns / 1000.0) / (cl_printed_microns / 1000.0),
            "CT_error_formula": "0.5*sqrt(DIFTR_error_percent^2+vd_error_percent^2)",
            "CL_error_formula": "0.5*sqrt(DIFLN_error_percent^2+vd_error_percent^2)",
            "CT_error_printed_percent": ct_error_printed,
            "CL_error_printed_percent": cl_error_printed,
            "final_bin_under_500": number(final.group(1)) < 500.0,
            "real_collision_count_matches_NMAX": int(real.group(1)) == conditions["real_collisions"],
            "finite_positive_transport": all(math.isfinite(x) and x > 0 for x in [vd_cm_per_us, dtr, dln, ct_from_d, cl_from_d]),
        },
        "semantic_note": "B=0: source DIFLN/DIFTR are longitudinal/transverse diffusion in the drift-aligned frame; DIFTR is not silently relabelled as a radial RMS. CT/CL are per the energy-resolution transport contract.",
        "status": "EXTRACTED_FOR_REVIEW",
    }
    checks = output["independent_checks"]
    if not checks["finite_positive_transport"] or not checks["real_collision_count_matches_NMAX"]:
        output["status"] = "INCOMPLETE_OR_INCONSISTENT"
    (point_dir / "transport_extract.json").write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps({"point": point, "status": output["status"], "vd_cm_per_us": vd_cm_per_us, "CT_mm_per_sqrt_cm": ct_from_d, "CL_mm_per_sqrt_cm": cl_from_d, "CT_error_percent": ct_error_independent, "CL_error_percent": cl_error_independent, "final_energy_bin": number(final.group(1))}))
    return 0 if output["status"] == "EXTRACTED_FOR_REVIEW" else 1


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        print(f"EXTRACTION_REJECTED: {exc}", file=sys.stderr)
        raise SystemExit(2)
