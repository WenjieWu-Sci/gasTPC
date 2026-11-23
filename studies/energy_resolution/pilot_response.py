#!/usr/bin/env python3
"""Minimal electron-level response and analysis for the ideal S5 core pilot."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import gaussian_kde

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from studies.energy_resolution.response import _event_rng

CT = 1.887206
CL = 0.733480
VD = 0.2819
W_EV = 26.4
FANO = 0.16
ENC = 70.0
REGION_FRACTION = 0.9999


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_layout(path, mask_path):
    layout = json.loads(Path(path).read_text())
    assert layout["schema_version"] == "detector-layout-v1"
    assert layout["status"] == "IDEAL_GEOMETRY_NOT_VERIFIED_HARDWARE"
    mask = json.loads(Path(mask_path).read_text())
    assert sha256(mask_path) == layout["readable_mask"]["sha256"]
    assert mask["mask_id"] == layout["readable_mask"]["mask_id"]
    cells = layout["cells"]
    centers = np.array([cell["center_mm"] for cell in cells], dtype=float)
    return {
        "path": str(path), "sha256": sha256(path), "layout": layout, "cells": cells,
        "centers": centers, "tree": cKDTree(centers),
        "vertices": [np.asarray(cell["vertices_mm"], dtype=float) for cell in cells],
        "readable": np.array([cell["readable"] for cell in cells], dtype=bool),
    }


def inside_polygon(points, vertices):
    inside = np.ones(len(points), dtype=bool)
    for index, start in enumerate(vertices):
        end = vertices[(index + 1) % len(vertices)]
        cross = ((end[0] - start[0]) * (points[:, 1] - start[1])
                 - (end[1] - start[1]) * (points[:, 0] - start[0]))
        length = math.hypot(end[0] - start[0], end[1] - start[1])
        inside &= cross / length >= -1e-9
    return inside


def assign_cells(points, layout):
    """Assign minimum cell_id among all containing cells via bounding-radius candidates."""
    if len(points) == 0:
        return np.empty(0, dtype=np.int64)
    cell_ids = [cell["cell_id"] for cell in layout["cells"]]
    if "max_radius" not in layout:
        centers = layout["tree"].data
        radii = [float(np.max(np.linalg.norm(vertices - centers[index], axis=1)))
                 for index, vertices in enumerate(layout["vertices"])]
        layout["max_radius"] = max(radii)
    candidate_lists = layout["tree"].query_ball_point(points, r=layout["max_radius"])
    lengths = np.fromiter((len(candidates) for candidates in candidate_lists), dtype=np.int64)
    assigned = np.full(len(points), -1, dtype=np.int64)
    if lengths.sum() == 0:
        return assigned
    owners = np.repeat(np.arange(len(points)), lengths)
    candidates = np.concatenate(candidate_lists).astype(np.int64, copy=False)
    order = sorted(range(len(cell_ids)), key=lambda index: cell_ids[index])
    rank = {cell_index: position for position, cell_index in enumerate(order)}
    best_rank = np.full(len(points), len(order), dtype=np.int64)
    pair_order = np.argsort(candidates, kind="stable")
    sorted_candidates = candidates[pair_order]
    sorted_owners = owners[pair_order]
    present, starts = np.unique(sorted_candidates, return_index=True)
    ends = np.append(starts[1:], len(sorted_candidates))
    for cell_index, start, end in sorted(zip(present, starts, ends),
                                         key=lambda item: cell_ids[item[0]]):
        pending = sorted_owners[start:end]
        pending = pending[best_rank[pending] > rank[cell_index]]
        if pending.size:
            inside = inside_polygon(points[pending], layout["vertices"][cell_index])
            improved = pending[inside]
            assigned[improved] = cell_index
            best_rank[improved] = rank[cell_index]
    return assigned


def select_region(counts, readable, cell_ids, primary, fraction=REGION_FRACTION):
    if primary == 0:
        return np.zeros(len(counts), dtype=bool), "ZERO_PRIMARY"
    target = fraction * primary
    available = int(counts[readable].sum())
    if available < target:
        return np.zeros(len(counts), dtype=bool), "REGION_UNATTAINABLE"
    order = sorted(np.flatnonzero(readable), key=lambda i: (-counts[i], cell_ids[i]))
    mask = np.zeros(len(counts), dtype=bool)
    retained = 0
    for index in order:
        if retained >= target:
            break
        mask[index] = True
        retained += int(counts[index])
    return mask, "OK"


def respond_event(event, steps, layout, diffusion_seed, enc_seed, ct=CT, w_eV=W_EV, batch_assignment=False, record_occupancy=False,
                  record_channel_counts=False):
    cells = layout["cells"]
    ids = [cell["cell_id"] for cell in cells]
    counts = np.zeros(len(cells), dtype=np.int64)
    outside = 0
    diffusion_rng = _event_rng(diffusion_seed, str(event["eventID"]), "diffusion")
    enc_rng = _event_rng(enc_seed, str(event["eventID"]), "enc")
    primary = 0
    surviving = 0
    clouds = []
    for row in steps:
        n_primary = int(row["n_e_primary"])
        n_surviving = int(row["n_e"])
        assert n_primary == n_surviving, "ideal noble-gas pilot requires attachment=0"
        sigma = ct * math.sqrt(float(row["drift_cm"]))
        primary += n_primary
        surviving += n_surviving
        for start in range(0, n_surviving, 250000):
            size = min(250000, n_surviving - start)
            points = diffusion_rng.normal(0.0, sigma, size=(size, 2))
            points[:, 0] += float(row["x_mm"])
            points[:, 1] += float(row["y_mm"])
            if batch_assignment:
                clouds.append(points)
                continue
            assigned = assign_cells(points, layout)
            outside += int(np.count_nonzero(assigned < 0))
            valid = assigned[assigned >= 0]
            counts += np.bincount(valid, minlength=len(cells)).astype(np.int64)
    if clouds:
        assigned = assign_cells(np.concatenate(clouds), layout)
        outside = int(np.count_nonzero(assigned < 0))
        counts += np.bincount(assigned[assigned >= 0], minlength=len(cells))
    assert primary == int(event["n_e_primary_total"])
    assert surviving == int(event["n_e_surviving_total"])
    assert int(counts.sum()) + outside == surviving
    mask, status = select_region(counts, layout["readable"], ids, primary)
    selected = np.flatnonzero(mask)
    unreadable = int(counts[~layout["readable"]].sum())
    unselected = int(counts[layout["readable"] & ~mask].sum())
    attachment = primary - surviving
    conservation = int(counts[mask].sum()) + unselected + unreadable + outside + attachment - primary
    assert conservation == 0
    qhat0 = qhat70 = noise_sum = ehat0 = ehat70 = None
    sparse = []
    if status == "OK":
        noise = enc_rng.normal(0.0, ENC, size=len(selected))
        for index, value in zip(selected, noise):
            sparse.append({"event_id": event["eventID"], "cell_id": ids[index],
                           "channel": cells[index].get("channel", ids[index]),
                           "position": cells[index].get("position"),
                           "role": cells[index].get("role"), "enc0_e": int(counts[index]),
                           "noise_e": float(value), "enc70_e": float(counts[index] + value)})
        qhat0 = float(counts[mask].sum())
        noise_sum = math.fsum(row["noise_e"] for row in sparse)
        qhat70 = qhat0 + noise_sum
        ehat0 = w_eV * qhat0 / 1000.0
        ehat70 = w_eV * qhat70 / 1000.0
    result = {
        "event_id": int(event["eventID"]), "status": status,
        "edep_keV": float(event["edep_total_keV"]),
        "niel_keV": float(event["niel_total_keV"]),
        "eion_keV": float(event["eion_total_keV"]),
        "primary": primary, "surviving": surviving, "attachment": attachment,
        "outside": outside, "unreadable": unreadable, "unselected_readable": unselected,
        "M": len(selected), "qhat0": qhat0, "qhat70": qhat70, "noise_sum": noise_sum,
        "Ehat0_keV": ehat0, "Ehat70_keV": ehat70,
        "conservation_error": conservation,
        "selection_proxy": "noiseless realized electron counts (MC qbar proxy)",
    }
    if record_occupancy:
        result["M_hit"] = int(np.count_nonzero(counts[layout["readable"]]))
    if record_channel_counts:
        result["channel_counts"] = counts
    return result, sparse


def numeric_width(values):
    values = np.asarray(values, dtype=float)
    if len(values) < 3 or np.allclose(values, values[0]):
        return {"E_peak_keV": None, "FWHM_keV": None, "R_FWHM": None,
                "method": "INSUFFICIENT_DATA"}
    mean = float(np.mean(values))
    sigma = float(np.std(values, ddof=1))
    kde = gaussian_kde(values)
    low = float(np.min(values))
    high = float(np.max(values))
    span = max(high - low, 0.1 * mean, 1.0)
    for _ in range(6):
        grid = np.linspace(low - 0.2 * span, high + 0.2 * span, 4096)
        density = kde(grid)
        peak_index = int(np.argmax(density))
        peak = float(grid[peak_index])
        half = float(density[peak_index]) / 2.0
        left = np.flatnonzero(density[:peak_index] < half)
        right = np.flatnonzero(density[peak_index + 1:] < half)
        if len(left) and len(right):
            left_x = float(grid[left[-1]])
            right_x = float(grid[peak_index + 1 + right[0]])
            fwhm = right_x - left_x
            return {"E_peak_keV": peak, "FWHM_keV": fwhm,
                    "R_FWHM": fwhm / peak if peak > 0 else None,
                    "method": "GaussianKDE Scott; 4096-grid nearest half-max bracket"}
        low -= span
        high += span
        span *= 2.0
    return {"E_peak_keV": peak, "FWHM_keV": None, "R_FWHM": None,
            "method": "FWHM_CROSSINGS_NOT_BRACKETED"}


def summarize(values):
    values = np.asarray(values, dtype=float)
    if not len(values):
        return {"n": 0, "mean": None, "sigma": None, "R_sigma": None,
                "E_peak_keV": None, "FWHM_keV": None, "R_FWHM": None}
    mean = float(np.mean(values))
    sigma = float(np.std(values, ddof=1)) if len(values) > 1 else None
    return {"n": len(values), "mean": mean, "sigma": sigma,
            "R_sigma": 2.355 * sigma / mean if sigma is not None and mean else None,
            "width_note": "INSUFFICIENT_FOR_STABLE_WIDTH" if len(values) < 20 else "EXPLORATORY_N50",
            **numeric_width(values)}


def analyze_point(point_dir, layout, diffusion_seed, enc_seed, output_dir,
                  ct=CT, cl=CL, vd=VD, pressure_bar=1.0, *, gas="Ar",
                  w_eV=W_EV, fano=FANO, field=200.0, reference="accepted NMAX100 diagnostic point; not full transport matrix"):
    config = json.loads((point_dir / "config.json").read_text())
    if (config["gas"], config["gas_pressure_bar"]) != (gas, pressure_bar):
        raise ValueError("response gas or pressure differs from deposits")
    output_dir.mkdir(parents=True, exist_ok=False)
    with (point_dir / "deposit_events.csv").open(newline="") as stream:
        events = list(csv.DictReader(stream))
    grouped = {event["eventID"]: [] for event in events}
    with (point_dir / "deposit_steps.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            grouped[row["eventID"]].append(row)
    records = []
    sparse = []
    for event in events:
        record, channels = respond_event(event, grouped[event["eventID"]], layout,
                                         diffusion_seed, enc_seed, ct, w_eV)
        records.append(record)
        sparse.extend(channels)
    event_fields = ["event_id", "status", "edep_keV", "niel_keV", "eion_keV",
                    "primary", "surviving", "attachment", "outside", "unreadable",
                    "unselected_readable", "M", "qhat0", "qhat70", "noise_sum",
                    "Ehat0_keV", "Ehat70_keV", "conservation_error", "selection_proxy"]
    with (output_dir / "response_events.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=event_fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    cell_fields = ["event_id", "cell_id", "channel", "position", "role", "enc0_e", "noise_e", "enc70_e"]
    with (output_dir / "response_cells.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=cell_fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(sparse)
    q = float(config["energy_keV"])
    eligible = [row for row in records if row["status"] == "OK"]
    summary = {
        "point_id": point_dir.name, "requested_events": len(events), "completed_events": len(records),
        "peak_events": len(eligible), "region_unattainable": sum(row["status"] == "REGION_UNATTAINABLE" for row in records),
        "Q_keV": q, "Edep_mean_keV": float(np.mean([row["edep_keV"] for row in records])),
        "escape_fraction_mean": float(np.mean([(q - row["edep_keV"]) / q for row in records])),
        "full_energy_efficiency": float(np.mean([abs(row["edep_keV"] - q) <= max(1.0, 0.001 * q) for row in records])),
        "primary_mean": float(np.mean([row["primary"] for row in records])),
        "outside_fraction_mean": float(np.mean([row["outside"] / row["primary"] if row["primary"] else 0 for row in records])),
        "unselected_fraction_mean": float(np.mean([row["unselected_readable"] / row["primary"] if row["primary"] else 0 for row in records])),
        "unselected_fraction_ok": float(np.mean([row["unselected_readable"] / row["primary"] for row in eligible])) if eligible else None,
        "M_mean": float(np.mean([row["M"] for row in eligible])) if eligible else None,
        "M_min": min((row["M"] for row in eligible), default=None),
        "M_max": max((row["M"] for row in eligible), default=None),
        "conservation_error_max": max(abs(row["conservation_error"]) for row in records),
        "ENC0": summarize([row["Ehat0_keV"] for row in eligible]),
        "ENC70": summarize([row["Ehat70_keV"] for row in eligible]),
        "diffusion_seed": diffusion_seed, "enc_seed": enc_seed,
        "response_events_sha256": sha256(output_dir / "response_events.csv"),
        "response_cells_sha256": sha256(output_dir / "response_cells.csv"),
    }
    manifest = {
        "schema": "s5-core-pilot-response-v1", "ideal_pilot": True,
        "point_id": point_dir.name, "source_config_sha256": sha256(point_dir / "config.json"),
        "steps_sha256": sha256(point_dir / "deposit_steps.csv"),
        "events_sha256": sha256(point_dir / "deposit_events.csv"),
        "layout_sha256": layout["sha256"], "mask_sha256": layout["layout"]["readable_mask"]["sha256"],
        "transport": {"gas": gas, "pressure_bar": pressure_bar, "field_V_per_cm": field,
                      "vd_cm_per_us": vd, "CT_mm_per_sqrt_cm": ct, "CL_mm_per_sqrt_cm": cl,
                      "reference": reference},
        "W_eV": w_eV, "F": fano, "ENC_e_rms": ENC,
        "region": {"fraction": REGION_FRACTION, "denominator": "n_e_primary",
                   "proxy": "noiseless realized electron counts, not analytic qbar integration"},
        "seeds": {"diffusion": diffusion_seed, "enc": enc_seed},
        "summary": summary,
        "output_sha256": {"response_events.csv": summary["response_events_sha256"],
                          "response_cells.csv": summary["response_cells_sha256"]},
        "code_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
        "dirty_provenance": subprocess.check_output(["git", "status", "--porcelain"], text=True).splitlines(),
    }
    (output_dir / "response-manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return records, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--deposit-root", type=Path, required=True)
    parser.add_argument("--array98-layout", type=Path, required=True)
    parser.add_argument("--array98-mask", type=Path, required=True)
    parser.add_argument("--large-layout", type=Path, required=True)
    parser.add_argument("--large-mask", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--pressure-bar", type=float, default=1.0)
    parser.add_argument("--ct", type=float, default=CT)
    parser.add_argument("--cl", type=float, default=CL)
    parser.add_argument("--vd", type=float, default=VD)
    args = parser.parse_args()
    if not all(np.isfinite(value) and value > 0 for value in (args.pressure_bar, args.ct, args.cl, args.vd)):
        raise ValueError("pressure and transport parameters must be finite and positive")
    if args.output_dir.exists():
        raise ValueError("output-dir must be new")
    args.output_dir.mkdir(parents=True)
    lab = load_layout(args.array98_layout, args.array98_mask)
    large = load_layout(args.large_layout, args.large_mask)
    point_dirs = sorted(path for path in args.deposit_root.iterdir()
                        if path.is_dir() and (path / "manifest.json").is_file())
    all_records = {}
    summaries = []
    for index, point_dir in enumerate(point_dirs):
        manifest = json.loads((point_dir / "manifest.json").read_text())
        if manifest["status"] != "COMPLETE":
            summaries.append({"point_id": point_dir.name, "status": manifest["status"],
                              "error": "deposit incomplete"})
            continue
        layout = lab if point_dir.name.startswith("A-") else large
        records, summary = analyze_point(point_dir, layout, 71000 + 100 * index,
                                         81000 + 100 * index, args.output_dir / point_dir.name,
                                         args.ct, args.cl, args.vd, args.pressure_bar)
        all_records[point_dir.name] = records
        summaries.append(summary)
        print(json.dumps({"point_id": point_dir.name, "peak_events": summary["peak_events"],
                          "R0_sigma": summary["ENC0"]["R_sigma"],
                          "R70_sigma": summary["ENC70"]["R_sigma"],
                          "R0_FWHM": summary["ENC0"]["R_FWHM"],
                          "R70_FWHM": summary["ENC70"]["R_FWHM"]}), flush=True)
    with (args.output_dir / "summary.json").open("w") as stream:
        json.dump({"schema": "s5-core-pilot-summary-v1", "ideal_pilot": True,
                   "points": summaries}, stream, indent=2)
        stream.write("\n")
    with (args.output_dir / "summary.csv").open("w", newline="") as stream:
        fields = ["point_id", "completed_events", "peak_events", "Q_keV", "Edep_mean_keV",
                  "escape_fraction_mean", "full_energy_efficiency", "outside_fraction_mean",
                  "unselected_fraction_mean", "unselected_fraction_ok", "M_mean", "M_min", "M_max",
                  "R0_sigma", "R70_sigma", "R0_FWHM", "R70_FWHM", "E0_mean", "E70_mean"]
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in summaries:
            writer.writerow({
                "point_id": row["point_id"], "completed_events": row["completed_events"],
                "peak_events": row["peak_events"], "Q_keV": row["Q_keV"],
                "Edep_mean_keV": row["Edep_mean_keV"],
                "escape_fraction_mean": row["escape_fraction_mean"],
                "full_energy_efficiency": row["full_energy_efficiency"],
                "outside_fraction_mean": row["outside_fraction_mean"],
                "unselected_fraction_mean": row["unselected_fraction_mean"],
                "unselected_fraction_ok": row["unselected_fraction_ok"],
                "M_mean": row["M_mean"], "M_min": row["M_min"], "M_max": row["M_max"],
                "R0_sigma": row["ENC0"]["R_sigma"], "R70_sigma": row["ENC70"]["R_sigma"],
                "R0_FWHM": row["ENC0"]["R_FWHM"], "R70_FWHM": row["ENC70"]["R_FWHM"],
                "E0_mean": row["ENC0"]["mean"], "E70_mean": row["ENC70"]["mean"],
            })
    return all_records, summaries


if __name__ == "__main__":
    main()
