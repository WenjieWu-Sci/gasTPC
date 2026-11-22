"""Explicit ideal 98-channel and 1200-mm convex-cell layout generation.

Roles are archival labels, never readability. A named, hashed mask JSON is a
required input. No gas-side lateral boundary is inferred for the real 98 array.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path
from typing import Sequence

from .geometry import (
    ConvexPolygonCell,
    clean_convex_vertices,
    clip_convex,
    convex_area,
    validate_nonoverlap,
)

LAYOUT_SCHEMA = "detector-layout-v1"
MASK_SCHEMA = "readable-mask-v1"


def sha256_file(path: str | Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _no_duplicate_objects(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def read_json(path: str | Path) -> tuple[dict, str]:
    path = Path(path)
    raw = path.read_bytes()
    try:
        value = json.loads(raw, object_pairs_hook=_no_duplicate_objects)
    except (json.JSONDecodeError, UnicodeDecodeError) as error:
        raise ValueError(f"cannot parse JSON {path}: {error}") from error
    if not isinstance(value, dict):
        raise ValueError("JSON root must be an object")
    return value, hashlib.sha256(raw).hexdigest()


def _exact_keys(value: dict, required: set[str], name: str) -> None:
    keys = set(value)
    missing = sorted(required - keys)
    unknown = sorted(keys - required)
    if missing:
        raise ValueError(f"{name} missing fields: {','.join(missing)}")
    if unknown:
        raise ValueError(f"{name} unknown fields: {','.join(unknown)}")


def _positive_finite(value, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be finite and positive")
    return float(value)


@dataclass(frozen=True)
class ReadableMask:
    mask_id: str
    status: str
    synthetic: bool
    sha256: str
    selection: dict

    def resolve(self, cell_ids: Sequence[str]) -> list[bool]:
        mode = self.selection["mode"]
        if mode == "all":
            return [True] * len(cell_ids)
        entries = self.selection["entries"]
        if set(entries) != set(cell_ids) or len(entries) != len(cell_ids):
            missing = sorted(set(cell_ids) - set(entries))
            unknown = sorted(set(entries) - set(cell_ids))
            raise ValueError(f"mask channel mismatch; missing={missing}, unknown={unknown}")
        return [entries[cell_id] for cell_id in cell_ids]


def load_mask(path: str | Path, layout_config_sha256: str) -> ReadableMask:
    value, digest = read_json(path)
    _exact_keys(value, {"schema_version", "mask_id", "status", "synthetic",
                        "layout_config_sha256", "selection"}, "mask")
    if value["schema_version"] != MASK_SCHEMA:
        raise ValueError("unknown readable-mask schema")
    for name in ("mask_id", "status"):
        if not isinstance(value[name], str) or not value[name].strip():
            raise ValueError(f"mask {name} must be nonempty")
    if not isinstance(value["synthetic"], bool):
        raise ValueError("mask synthetic must be bool")
    if value["layout_config_sha256"] != layout_config_sha256:
        raise ValueError("mask is bound to a different layout config hash")
    selection = value["selection"]
    if not isinstance(selection, dict) or "mode" not in selection:
        raise ValueError("mask selection.mode is required")
    mode = selection["mode"]
    if mode == "all":
        _exact_keys(selection, {"mode"}, "mask all selection")
    elif mode == "explicit":
        _exact_keys(selection, {"mode", "entries"}, "mask explicit selection")
        entries = selection["entries"]
        if not isinstance(entries, dict) or not entries:
            raise ValueError("explicit mask entries must be a nonempty object")
        if any(not isinstance(channel, str) or not channel or not isinstance(readable, bool)
               for channel, readable in entries.items()):
            raise ValueError("mask entries require string channels and boolean values")
    else:
        raise ValueError(f"unknown mask selection mode: {mode}")
    return ReadableMask(value["mask_id"], value["status"], value["synthetic"], digest, selection)


def regular_hex(cell_id: str, center: Sequence[float], pitch_mm: float,
                readable: bool = True) -> ConvexPolygonCell:
    """Pointy-top hex with vertical left/right edges and nearest pitch=2*apothem."""
    radius = pitch_mm / math.sqrt(3.0)
    vertices = []
    for index in range(6):
        angle = math.radians(30.0 + 60.0 * index)
        vertices.append((float(center[0]) + radius * math.cos(angle),
                         float(center[1]) + radius * math.sin(angle)))
    return ConvexPolygonCell(cell_id, vertices, readable)


def _regular_polygon(radius: float, segments: int) -> list[tuple[float, float]]:
    return [(radius * math.cos(2.0 * math.pi * index / segments),
             radius * math.sin(2.0 * math.pi * index / segments)) for index in range(segments)]


def _cell_payload(cell: ConvexPolygonCell, **extra) -> dict:
    return {
        "cell_id": cell.cell_id,
        "center_mm": extra.pop("center_mm"),
        "vertices_mm": [[float(vertex[0]), float(vertex[1])] for vertex in cell.vertices_mm],
        "area_mm2": cell.area_mm2,
        "readable": cell.readable,
        **extra,
    }


def _layout_base(config: dict, config_sha256: str, mask: ReadableMask,
                 layout_type: str, cells: list[dict], summary: dict) -> dict:
    return {
        "schema_version": LAYOUT_SCHEMA,
        "status": "IDEAL_GEOMETRY_NOT_VERIFIED_HARDWARE",
        "layout_type": layout_type,
        "layout_id": config["layout_id"],
        "layout_config_sha256": config_sha256,
        "layout_config": config,
        "readable_mask": {
            "mask_id": mask.mask_id, "status": mask.status,
            "synthetic": mask.synthetic, "sha256": mask.sha256,
            "selection": mask.selection,
        },
        "units": {"length": "mm", "area": "mm^2", "angle": "radian"},
        "polygon_orientation": "counter-clockwise strict convex",
        "shared_boundary_rule": "sigma=0 candidates include boundaries; lexicographically smallest cell_id owns a shared point",
        "outside_rule": "1-sum(all cell Gaussian probabilities); no readable-mask renormalization",
        "cells": cells,
        "summary": summary,
    }


def generate_array98(config_path: str | Path, mask_path: str | Path,
                     repo_root: str | Path) -> dict:
    config, config_hash = read_json(config_path)
    required = {"schema_version", "layout_id", "source_csv", "source_sha256",
                "pitch_mm", "hex_orientation", "lattice_reference_origin_mm",
                "nominal_center_rule", "max_raw_to_nominal_mm", "boundary_model"}
    _exact_keys(config, required, "array98 layout config")
    if config["schema_version"] != "ideal-array98-layout-v1":
        raise ValueError("unknown array98 layout schema")
    pitch = _positive_finite(config["pitch_mm"], "pitch_mm")
    if config["hex_orientation"] != "pointy-top-flat-left-right":
        raise ValueError("unsupported hex orientation")
    if config["nominal_center_rule"] != "rounded-axial-indices-then-zero-sensitive-centroid":
        raise ValueError("unsupported nominal center rule")
    if config["boundary_model"] != "cell-union-only-real-lateral-gas-boundary-OPEN":
        raise ValueError("array98 lateral boundary must remain explicit OPEN")
    origin = config["lattice_reference_origin_mm"]
    if not isinstance(origin, list) or len(origin) != 2 or not all(isinstance(v, (int, float)) for v in origin):
        raise ValueError("lattice_reference_origin_mm must contain two numbers")
    maximum_residual = _positive_finite(config["max_raw_to_nominal_mm"], "max_raw_to_nominal_mm")
    mask = load_mask(mask_path, config_hash)
    root = Path(repo_root).resolve()
    source = (root / config["source_csv"]).resolve()
    if root not in source.parents:
        raise ValueError("source_csv must remain inside the repository")
    if sha256_file(source) != config["source_sha256"]:
        raise ValueError("array_98ch.csv content hash mismatch")
    rows = []
    with source.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(line for line in stream if not line.startswith("#"))
        if reader.fieldnames != ["channel", "position", "x_mm", "y_mm", "role"]:
            raise ValueError("array_98ch.csv header mismatch")
        for row in reader:
            if None in row or any(row[name] is None for name in reader.fieldnames):
                raise ValueError("malformed array_98ch.csv row")
            if row["role"] not in {"sensitive", "veto"}:
                raise ValueError("unknown array98 role")
            rows.append({
                "channel": row["channel"], "position": row["position"],
                "x_mm": float(row["x_mm"]), "y_mm": float(row["y_mm"]), "role": row["role"],
            })
    if len(rows) != 98:
        raise ValueError("array98 source must contain exactly 98 rows")
    if len({row["channel"] for row in rows}) != 98 or len({row["position"] for row in rows}) != 98:
        raise ValueError("channel and position identities must be unique")
    if any(not math.isfinite(row[name]) for row in rows for name in ("x_mm", "y_mm")):
        raise ValueError("nonfinite array98 coordinate")
    row_height = pitch * math.sqrt(3.0) / 2.0
    lattice = []
    for row in rows:
        axial_r = round((row["y_mm"] - origin[1]) / row_height)
        axial_q = round((row["x_mm"] - origin[0] - 0.5 * pitch * axial_r) / pitch)
        nominal = [origin[0] + pitch * axial_q + 0.5 * pitch * axial_r,
                   origin[1] + row_height * axial_r]
        lattice.append({"row": row, "q": axial_q, "r": axial_r, "uncentered": nominal})
    sensitive = [item["uncentered"] for item in lattice if item["row"]["role"] == "sensitive"]
    centroid = [math.fsum(point[axis] for point in sensitive) / len(sensitive) for axis in (0, 1)]
    for item in lattice:
        item["center"] = [item["uncentered"][0] - centroid[0], item["uncentered"][1] - centroid[1]]
    residuals = [math.hypot(item["center"][0] - item["row"]["x_mm"],
                            item["center"][1] - item["row"]["y_mm"]) for item in lattice]
    if max(residuals) > maximum_residual:
        raise ValueError("raw coordinates are incompatible with the declared ideal lattice")
    cell_ids = [item["row"]["channel"] for item in lattice]
    readable = mask.resolve(cell_ids)
    cells = [regular_hex(channel, item["center"], pitch, flag)
             for channel, item, flag in zip(cell_ids, lattice, readable)]
    overlap_checks = validate_nonoverlap(cells)
    payloads = []
    for item, cell, flag in zip(lattice, cells, readable):
        payloads.append(_cell_payload(
            cell, center_mm=item["center"], channel=item["row"]["channel"],
            position=item["row"]["position"], role=item["row"]["role"],
            raw_center_mm=[item["row"]["x_mm"], item["row"]["y_mm"]],
            lattice_q=item["q"], lattice_r=item["r"]))
    hex_area = cells[0].area_mm2
    summary = {
        "cell_count": len(cells),
        "role_counts": {role: sum(row["role"] == role for row in rows) for role in ("sensitive", "veto")},
        "ideal_test_readable_count": sum(readable),
        "pitch_mm": pitch,
        "nominal_hex_area_mm2": hex_area,
        "cell_area_sum_mm2": math.fsum(cell.area_mm2 for cell in cells),
        "overlap_pairs_checked": overlap_checks,
        "overlap_pairs_rejected": 0,
        "max_raw_to_nominal_residual_mm": max(residuals),
        "raw_sensitive_centroid_mm": [math.fsum(row[axis] for row in rows if row["role"] == "sensitive")
                                      / len(sensitive) for axis in ("x_mm", "y_mm")],
        "nominal_sensitive_centroid_mm": [math.fsum(cell["center_mm"][axis] for cell in payloads
                                                   if cell["role"] == "sensitive") / len(sensitive)
                                          for axis in (0, 1)],
        "source_csv_sha256": config["source_sha256"],
        "lateral_gas_boundary": "OPEN; outside is plane minus cell union, not a verified gas boundary",
    }
    return _layout_base(config, config_hash, mask, "array98-ideal-hex", payloads, summary)


def generate_large(config_path: str | Path, mask_path: str | Path) -> dict:
    config, config_hash = read_json(config_path)
    required = {"schema_version", "layout_id", "diameter_mm", "pitch_mm",
                "hex_orientation", "boundary_rule", "boundary_segments", "origin_mm"}
    _exact_keys(config, required, "large layout config")
    if config["schema_version"] != "ideal-large-layout-v1":
        raise ValueError("unknown large layout schema")
    diameter = _positive_finite(config["diameter_mm"], "diameter_mm")
    pitch = _positive_finite(config["pitch_mm"], "pitch_mm")
    if config["hex_orientation"] != "pointy-top-flat-left-right":
        raise ValueError("unsupported hex orientation")
    if config["boundary_rule"] != "inscribed-regular-polygon-clip":
        raise ValueError("unsupported circle approximation")
    segments = config["boundary_segments"]
    if isinstance(segments, bool) or not isinstance(segments, int) or segments < 16:
        raise ValueError("boundary_segments must be an integer >=16")
    if config["origin_mm"] != [0, 0] and config["origin_mm"] != [0.0, 0.0]:
        raise ValueError("this ideal lattice requires an explicit [0,0] origin")
    mask = load_mask(mask_path, config_hash)
    radius = diameter / 2.0
    active = _regular_polygon(radius, segments)
    active_area = convex_area(active)
    circle_area = math.pi * radius * radius
    apothem = radius * math.cos(math.pi / segments)
    hex_radius = pitch / math.sqrt(3.0)
    row_height = pitch * math.sqrt(3.0) / 2.0
    limit = radius + 2.0 * hex_radius
    candidates = []
    for axial_r in range(-math.ceil(limit / row_height) - 1, math.ceil(limit / row_height) + 2):
        x_offset = 0.5 * pitch * axial_r
        q_limit = math.ceil((limit + abs(x_offset)) / pitch) + 1
        for axial_q in range(-q_limit, q_limit + 1):
            center = [pitch * axial_q + x_offset, row_height * axial_r]
            if math.hypot(*center) <= limit:
                candidates.append((axial_q, axial_r, center))
    candidates.sort(key=lambda item: (item[1], item[0]))
    full_cells = []
    for axial_q, axial_r, center in candidates:
        cell_id = f"hex_q{axial_q:+05d}_r{axial_r:+05d}"
        full_cells.append((axial_q, axial_r, center, regular_hex(cell_id, center, pitch)))
    cells = []
    metadata = []
    nominal_hex_area = pitch * pitch * math.sqrt(3.0) / 2.0
    for axial_q, axial_r, center, full in full_cells:
        vertices = full.vertices_mm
        if max(math.hypot(*vertex) for vertex in vertices) > apothem:
            clipped = clip_convex(vertices, active)
        else:
            clipped = clean_convex_vertices(vertices)
        if len(clipped) < 3:
            continue
        area = convex_area(clipped)
        if area <= 1e-10:
            continue
        cell = ConvexPolygonCell(full.cell_id, clipped).validate()
        cells.append(cell)
        metadata.append((axial_q, axial_r, center, abs(area - nominal_hex_area) > 1e-9))
    readable = mask.resolve([cell.cell_id for cell in cells])
    cells = [ConvexPolygonCell(cell.cell_id, cell.vertices_mm, flag).validate()
             for cell, flag in zip(cells, readable)]
    index_by_lattice = {(q, r): index for index, (q, r, _, _) in enumerate(metadata)}
    pairs = []
    for index, (q, r, _, _) in enumerate(metadata):
        for dq, dr in ((1, 0), (0, 1), (1, -1)):
            other = index_by_lattice.get((q + dq, r + dr))
            if other is not None:
                pairs.append((index, other))
    overlap_checks = validate_nonoverlap(cells, pairs)
    payloads = [_cell_payload(cell, center_mm=center, lattice_q=q, lattice_r=r,
                              edge_clipped=clipped)
                for cell, (q, r, center, clipped) in zip(cells, metadata)]
    cell_area_sum = math.fsum(cell.area_mm2 for cell in cells)
    coverage_residual = cell_area_sum - active_area
    if abs(coverage_residual) > max(1e-6, 1e-10 * active_area):
        raise ValueError(f"large layout coverage does not close: {coverage_residual} mm^2")
    edge_areas = [cell.area_mm2 for cell, meta in zip(cells, metadata) if meta[3]]
    summary = {
        "cell_count": len(cells),
        "full_hex_cell_count": len(cells) - len(edge_areas),
        "edge_clipped_cell_count": len(edge_areas),
        "ideal_test_readable_count": sum(cell.readable for cell in cells),
        "diameter_mm": diameter,
        "pitch_mm": pitch,
        "boundary_segments": segments,
        "boundary_rule": config["boundary_rule"],
        "nominal_hex_area_mm2": nominal_hex_area,
        "cell_area_sum_mm2": cell_area_sum,
        "active_polygon_area_mm2": active_area,
        "ideal_circle_area_mm2": circle_area,
        "coverage_residual_mm2": coverage_residual,
        "coverage_fraction_of_active_polygon": cell_area_sum / active_area,
        "coverage_fraction_of_ideal_circle": cell_area_sum / circle_area,
        "inscribed_polygon_area_deficit_fraction": (circle_area - active_area) / circle_area,
        "maximum_radial_sag_mm": radius - apothem,
        "edge_cell_area_min_mm2": min(edge_areas),
        "edge_cell_area_max_mm2": max(edge_areas),
        "overlap_pairs_checked": overlap_checks,
        "overlap_pairs_rejected": 0,
        "engineering_status": "ideal model only; not a verified NvDEx-100 engineering drawing",
    }
    return _layout_base(config, config_hash, mask, f"large-{diameter:g}mm-ideal-clipped-hex", payloads, summary)


def write_layout(result: dict, output: str | Path, summary_output: str | Path) -> dict:
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    encoded = (json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()
    output.write_bytes(encoded)
    digest = hashlib.sha256(encoded).hexdigest()
    artifact = {
        "schema_version": "layout-artifact-summary-v1",
        "layout_file": str(output),
        "layout_sha256": digest,
        "layout_bytes": len(encoded),
        "layout_type": result["layout_type"],
        "layout_id": result["layout_id"],
        "layout_config_sha256": result["layout_config_sha256"],
        "readable_mask_sha256": result["readable_mask"]["sha256"],
        "summary": result["summary"],
    }
    Path(summary_output).write_text(json.dumps(artifact, indent=2, allow_nan=False) + "\n")
    return artifact
