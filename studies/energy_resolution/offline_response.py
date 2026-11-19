"""S4-2b run_steps/run_events to convex-layout diffusion and ENC response.

This is an offline response manifest, not a complete Geant4 run manifest.
Electron integers are consumed as produced upstream; W is used only for Ehat
after charge summation and F is recorded without another random draw.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path
import platform
import re
import subprocess
import sys
from typing import Sequence

import numpy as np
import scipy

from .candidates import compute_cloud_probabilities
from .geometry import ConvexPolygonCell
from .layout import read_json, load_mask, sha256_file
from .response import (
    ENC_E_RMS,
    RNG_DERIVATION,
    ChargeCloud,
    _event_rng,
    _validate_seed,
    allocate_multinomial,
    select_region,
)
from .transport import TransportPoint

STEP_COLUMNS = [
    "eventID", "trackID", "pdg", "x_mm", "y_mm", "z_mm", "edep_keV",
    "n_e", "creator", "niel_keV", "eion_keV", "n_e_primary", "drift_cm",
]
EVENT_COLUMNS = [
    "eventID", "n_hits", "edep_total_keV", "zmin_mm", "zmax_mm", "rmax_mm",
    "x0_mm", "y0_mm", "z0_mm", "theta_deg", "phi_deg", "niel_total_keV",
    "eion_total_keV", "n_e_primary_total", "n_e_surviving_total",
]
EVENT_OPTIONAL_SUFFIX = ["primary_count"]
MANIFEST_SCHEMA = "offline-response-manifest-v1"
EVENT_SCHEMA = "offline-response-events-v1"
CELL_SCHEMA = "offline-response-sparse-cells-v1"
STEP_SCHEMA = "offline-response-step-diagnostics-v1"
STEP_CELL_SCHEMA = "offline-response-step-cell-diagnostics-v1"
ENERGY_ABS_TOLERANCE_KEV = 1e-3
ENERGY_REL_TOLERANCE = 1e-6
ADOPTED_W_F = {"Ar": (26.4, 0.16), "Xe": (22.0, 0.15)}


def _finite(value, name: str) -> float:
    if isinstance(value, bool):
        raise ValueError(f"{name} must be finite")
    try:
        result = float(value)
    except (TypeError, ValueError) as error:
        raise ValueError(f"{name} must be finite") from error
    if not math.isfinite(result):
        raise ValueError(f"{name} must be finite")
    return result


def _safe_id(value: str, name: str) -> str:
    if (not isinstance(value, str) or not value or value != value.strip()
            or any(character in value for character in ",\n\r")):
        raise ValueError(f"{name} must be nonempty, trimmed and CSV-safe")
    return value


def _parse_int(text: str, name: str, nonnegative: bool = True, signed: bool = False) -> int:
    pattern = r"-?(0|[1-9][0-9]*)" if signed else r"(0|[1-9][0-9]*)"
    if not isinstance(text, str) or not re.fullmatch(pattern, text):
        raise ValueError(f"{name} must be a canonical integer")
    value = int(text)
    if nonnegative and value < 0:
        raise ValueError(f"{name} must be nonnegative")
    return value


def _energy_close(actual: float, expected: float) -> bool:
    return abs(actual - expected) <= ENERGY_ABS_TOLERANCE_KEV + ENERGY_REL_TOLERANCE * abs(expected)


def _canonical_hash(value) -> str:
    encoded = json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    return hashlib.sha256(encoded).hexdigest()


@dataclass(frozen=True)
class ResponseConfig:
    values: dict
    sha256: str
    transport: TransportPoint

    @property
    def response_id(self) -> str:
        return self.values["response_id"]

    @property
    def gas(self) -> str:
        return self.values["gas"]

    @property
    def w_value_eV(self) -> float:
        return float(self.values["w_value_eV"])

    @property
    def region_fraction(self) -> float:
        return float(self.values["region_fraction"])

    @property
    def diffusion_seed(self) -> int:
        return int(self.values["diffusion_seed"])

    @property
    def enc_seed(self) -> int:
        return int(self.values["enc_seed"])

    @property
    def candidate_policy(self) -> str:
        return self.values.get("candidate_policy", "full")

    @property
    def candidate_tail_tolerance(self) -> float:
        return float(self.values.get("candidate_tail_probability_tolerance", 0.0))

    @property
    def integration_kwargs(self) -> dict:
        return {
            "relative_tolerance": float(self.values["integral_relative_tolerance"]),
            "absolute_tolerance_scale": float(self.values["integral_absolute_tolerance_scale"]),
            "max_subdivisions": int(self.values["integral_max_subdivisions"]),
        }


def load_response_config(path: str | Path) -> ResponseConfig:
    values, digest = read_json(path)
    required = {
        "schema_version", "response_id", "synthetic", "gas", "w_value_eV", "fano_factor",
        "attachment_mode", "transport", "region_fraction", "diffusion_seed", "enc_seed",
        "integral_relative_tolerance", "integral_absolute_tolerance_scale", "integral_max_subdivisions",
    }
    optional = {"candidate_policy", "candidate_tail_probability_tolerance"}
    missing = sorted(required - set(values))
    unknown = sorted(set(values) - required - optional)
    if missing or unknown:
        raise ValueError(f"response config fields mismatch; missing={missing}, unknown={unknown}")
    if values["schema_version"] != "offline-response-config-v1":
        raise ValueError("unknown offline response config schema")
    _safe_id(values["response_id"], "response_id")
    if values["synthetic"] is not True:
        raise ValueError("synthetic=True is required for S4-2b")
    if values["gas"] not in ADOPTED_W_F:
        raise ValueError("gas must be Ar or Xe")
    transport = TransportPoint.from_mapping(values["transport"])
    if transport.gas != values["gas"]:
        raise ValueError("response gas and transport gas mismatch")
    w = _finite(values["w_value_eV"], "w_value_eV")
    fano = _finite(values["fano_factor"], "fano_factor")
    expected_w, expected_f = ADOPTED_W_F[values["gas"]]
    if w != expected_w or fano != expected_f:
        raise ValueError("S4-2b requires the adopted Ar/Xe W/F baseline")
    if values["attachment_mode"] not in {"zero", "from_input"}:
        raise ValueError("attachment_mode must be zero or from_input")
    fraction = _finite(values["region_fraction"], "region_fraction")
    if not 0 < fraction <= 1:
        raise ValueError("region_fraction must be in (0,1]")
    _validate_seed("diffusion_seed", values["diffusion_seed"])
    _validate_seed("enc_seed", values["enc_seed"])
    for name in ("integral_relative_tolerance", "integral_absolute_tolerance_scale"):
        tolerance = _finite(values[name], name)
        if not 0 < tolerance < 1:
            raise ValueError(f"{name} must be in (0,1)")
    if (isinstance(values["integral_max_subdivisions"], bool)
            or not isinstance(values["integral_max_subdivisions"], int)
            or values["integral_max_subdivisions"] < 10):
        raise ValueError("integral_max_subdivisions must be an integer >=10")
    policy = values.get("candidate_policy", "full")
    if policy not in {"full", "bounded"}:
        raise ValueError("candidate_policy must be full or bounded")
    tail_tolerance = _finite(
        values.get("candidate_tail_probability_tolerance", 0.0),
        "candidate_tail_probability_tolerance")
    if tail_tolerance < 0 or (policy == "bounded" and tail_tolerance == 0):
        raise ValueError("bounded mode requires a positive candidate tail tolerance")
    return ResponseConfig(values, digest, transport)


@dataclass(frozen=True)
class LayoutBundle:
    cells: Sequence[ConvexPolygonCell]
    metadata: Sequence[dict]
    values: dict
    sha256: str
    config_sha256: str
    mask_sha256: str


def load_layout_bundle(layout_path: str | Path, config_path: str | Path,
                       mask_path: str | Path) -> LayoutBundle:
    layout, layout_hash = read_json(layout_path)
    config, config_hash = read_json(config_path)
    if layout.get("schema_version") != "detector-layout-v1":
        raise ValueError("unknown detector layout schema")
    if layout.get("status") != "IDEAL_GEOMETRY_NOT_VERIFIED_HARDWARE":
        raise ValueError("S4-2b accepts only the explicitly ideal S4-2a layout")
    if layout.get("layout_config_sha256") != config_hash or layout.get("layout_config") != config:
        raise ValueError("layout config hash or snapshot mismatch")
    mask = load_mask(mask_path, config_hash)
    embedded_mask = {
        "mask_id": mask.mask_id, "status": mask.status, "synthetic": mask.synthetic,
        "sha256": mask.sha256, "selection": mask.selection,
    }
    if layout.get("readable_mask") != embedded_mask:
        raise ValueError("layout and explicit mask identity mismatch")
    payloads = layout.get("cells")
    if not isinstance(payloads, list) or not payloads:
        raise ValueError("layout cells must be a nonempty list")
    ids = [payload.get("cell_id") for payload in payloads]
    if len(set(ids)) != len(ids):
        raise ValueError("layout cell ids must be unique")
    readable = mask.resolve(ids)
    cells = []
    for payload, flag in zip(payloads, readable):
        for name in ("vertices_mm", "center_mm"):
            if name not in payload:
                raise ValueError(f"layout cell missing {name}")
        if payload.get("readable") != flag:
            raise ValueError("layout cell readability differs from explicit mask")
        center = payload["center_mm"]
        if not isinstance(center, list) or len(center) != 2:
            raise ValueError("layout center_mm must have two coordinates")
        _finite(center[0], "center x")
        _finite(center[1], "center y")
        cells.append(ConvexPolygonCell(payload["cell_id"], payload["vertices_mm"], flag).validate())
    summary = layout.get("summary", {})
    if summary.get("cell_count") != len(cells):
        raise ValueError("layout summary cell_count mismatch")
    return LayoutBundle(cells, payloads, layout, layout_hash, config_hash, mask.sha256)


@dataclass(frozen=True)
class StepRecord:
    cloud: ChargeCloud
    edep_keV: float
    niel_keV: float
    eion_keV: float
    raw: dict


@dataclass(frozen=True)
class InputEvent:
    event_id: int
    hit_count: int
    edep_total_keV: float
    niel_total_keV: float
    eion_total_keV: float
    primary_total: int
    surviving_total: int
    steps: Sequence[StepRecord]
    raw: dict


def _read_csv(path: Path, expected_columns: list[str], optional_suffix: list[str] | None = None):
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        allowed = [expected_columns]
        if optional_suffix:
            allowed.append(expected_columns + optional_suffix)
        if reader.fieldnames not in allowed:
            raise ValueError(f"CSV schema mismatch in {path}: {reader.fieldnames}")
        rows = []
        for row in reader:
            if None in row or any(row.get(name) is None for name in reader.fieldnames):
                raise ValueError(f"malformed CSV row in {path}")
            rows.append(row)
        return reader.fieldnames, rows


def read_input_events(steps_path: str | Path, events_path: str | Path,
                      expected_steps_sha256: str | None = None,
                      expected_events_sha256: str | None = None) -> tuple[list[InputEvent], dict]:
    steps_path = Path(steps_path)
    events_path = Path(events_path)
    steps_hash = sha256_file(steps_path)
    events_hash = sha256_file(events_path)
    if expected_steps_sha256 is not None and steps_hash != expected_steps_sha256:
        raise ValueError("run_steps content hash mismatch")
    if expected_events_sha256 is not None and events_hash != expected_events_sha256:
        raise ValueError("run_events content hash mismatch")
    _, event_rows = _read_csv(events_path, EVENT_COLUMNS, EVENT_OPTIONAL_SUFFIX)
    event_map = {}
    event_raw = {}
    for row in event_rows:
        event_id = _parse_int(row["eventID"], "eventID")
        if event_id in event_map:
            raise ValueError(f"duplicate or ambiguous eventID {event_id}")
        totals = {
            "hit_count": _parse_int(row["n_hits"], "n_hits"),
            "edep": _finite(row["edep_total_keV"], "edep_total_keV"),
            "niel": _finite(row["niel_total_keV"], "niel_total_keV"),
            "eion": _finite(row["eion_total_keV"], "eion_total_keV"),
            "primary": _parse_int(row["n_e_primary_total"], "n_e_primary_total"),
            "surviving": _parse_int(row["n_e_surviving_total"], "n_e_surviving_total"),
        }
        if min(totals["edep"], totals["niel"], totals["eion"]) < 0:
            raise ValueError("event energy totals must be nonnegative")
        if totals["primary"] < totals["surviving"]:
            raise ValueError("event primary must be >= surviving")
        event_map[event_id] = totals
        event_raw[event_id] = row
    _, step_rows = _read_csv(steps_path, STEP_COLUMNS)
    grouped = {event_id: [] for event_id in event_map}
    seen_rows = set()
    for row in step_rows:
        identity = tuple(row[name] for name in STEP_COLUMNS)
        if identity in seen_rows:
            raise ValueError("fully duplicated run_steps row is ambiguous")
        seen_rows.add(identity)
        event_id = _parse_int(row["eventID"], "eventID")
        if event_id not in event_map:
            raise ValueError(f"run_steps references unknown eventID {event_id}")
        _parse_int(row["trackID"], "trackID")
        _parse_int(row["pdg"], "pdg", nonnegative=False, signed=True)
        _parse_int(row["creator"], "creator")
        x = _finite(row["x_mm"], "x_mm")
        y = _finite(row["y_mm"], "y_mm")
        _finite(row["z_mm"], "z_mm")
        drift = _finite(row["drift_cm"], "drift_cm")
        if drift < 0:
            raise ValueError("drift_cm must be nonnegative")
        edep = _finite(row["edep_keV"], "edep_keV")
        niel = _finite(row["niel_keV"], "niel_keV")
        eion = _finite(row["eion_keV"], "eion_keV")
        if min(edep, niel, eion) < 0 or not _energy_close(edep, niel + eion):
            raise ValueError("step Edep/NIEL/Eion is negative or does not close")
        primary = _parse_int(row["n_e_primary"], "n_e_primary")
        surviving = _parse_int(row["n_e"], "n_e")
        if primary < surviving:
            raise ValueError("step primary must be >= surviving")
        cloud = ChargeCloud(primary, surviving, x, y, drift).validate()
        grouped[event_id].append(StepRecord(cloud, edep, niel, eion, row))
    result = []
    for event_id in sorted(event_map):
        totals = event_map[event_id]
        steps = grouped[event_id]
        if totals["hit_count"] != len(steps):
            raise ValueError(f"event {event_id} n_hits does not match run_steps rows")
        energy_sums = {
            "edep": math.fsum(step.edep_keV for step in steps),
            "niel": math.fsum(step.niel_keV for step in steps),
            "eion": math.fsum(step.eion_keV for step in steps),
        }
        for key in ("edep", "niel", "eion"):
            if not _energy_close(totals[key], energy_sums[key]):
                raise ValueError(f"event {event_id} {key} total does not match run_steps")
        primary = sum(step.cloud.n_e_primary for step in steps)
        surviving = sum(step.cloud.n_e_surviving for step in steps)
        if totals["primary"] != primary or totals["surviving"] != surviving:
            raise ValueError(f"event {event_id} primary/surviving total mismatch")
        if not steps and any(totals[key] != 0 for key in ("edep", "niel", "eion", "primary", "surviving")):
            raise ValueError("zero-hit event must have zero energy and electron totals")
        result.append(InputEvent(
            event_id, totals["hit_count"], totals["edep"], totals["niel"], totals["eion"],
            totals["primary"], totals["surviving"], steps, event_raw[event_id]))
    identities = {
        "run_steps": {"path": str(steps_path), "sha256": steps_hash,
                      "expected_sha256": expected_steps_sha256, "rows": len(step_rows)},
        "run_events": {"path": str(events_path), "sha256": events_hash,
                       "expected_sha256": expected_events_sha256, "rows": len(event_rows)},
        "energy_tolerance": {"abs_keV": ENERGY_ABS_TOLERANCE_KEV, "relative": ENERGY_REL_TOLERANCE},
    }
    return result, identities


def _status_for_event(event: InputEvent, qbar, primary_total, fraction, cells):
    if event.hit_count == 0 and primary_total == 0:
        return np.zeros(len(cells), dtype=bool), "ZERO_DEPOSITION", "zero-deposition event; no peak statistic"
    if primary_total == 0:
        return np.zeros(len(cells), dtype=bool), "ZERO_PRIMARY", "zero full-primary denominator"
    mask, status = select_region(qbar, primary_total, fraction, cells)
    reason = ("minimal readable qbar prefix reaching full-primary target" if status == "OK"
              else "all readable qbar is below the full-primary target")
    return mask, status, reason


def process_event(event: InputEvent, layout: LayoutBundle, config: ResponseConfig) -> tuple[dict, list[dict], list[dict], list[dict]]:
    if config.values["attachment_mode"] == "zero":
        for step in event.steps:
            if step.cloud.n_e_primary != step.cloud.n_e_surviving:
                raise ValueError("attachment_mode=zero requires n_e_primary == n_e")
    cells = layout.cells
    qbar = np.zeros(len(cells), dtype=np.float64)
    allocated = np.zeros(len(cells), dtype=np.int64)
    readable_mask = np.array([cell.readable for cell in cells], dtype=bool)
    unreadable_mask = ~readable_mask
    diffusion_rng = _event_rng(config.diffusion_seed, str(event.event_id), "diffusion")
    enc_rng = _event_rng(config.enc_seed, str(event.event_id), "enc")
    outside_actual = 0
    candidate_tail_actual = 0
    unreadable_actual = 0
    expected_outside_terms = []
    expected_outside_upper_terms = []
    expected_candidate_tail_terms = []
    maximum_closure_error = 0.0
    expected_integral_error = 0.0
    integration_evaluations = 0
    candidate_cell_evaluations = 0
    step_rows = []
    step_cell_rows = []
    for step_index, step in enumerate(event.steps):
        cloud = step.cloud
        sigma = config.transport.sigma_mm(cloud.drift_cm)
        result = compute_cloud_probabilities(
            cloud.x_mm, cloud.y_mm, sigma, cells, config.candidate_policy,
            config.candidate_tail_tolerance, config.integration_kwargs)
        probabilities = result.probabilities
        maximum_closure_error = max(maximum_closure_error, abs(result.closure_error))
        surviving = int(cloud.n_e_surviving)
        qbar += surviving * probabilities
        expected_outside_terms.append(surviving * result.outside_allocation)
        expected_outside_upper_terms.append(surviving * result.outside_upper)
        expected_candidate_tail_terms.append(surviving * result.candidate_tail)
        expected_integral_error += surviving * result.probability_error
        allocation = allocate_multinomial(
            surviving,
            np.concatenate([probabilities, [result.outside_allocation, result.candidate_tail]]),
            diffusion_rng)
        allocated += allocation[:-2]
        outside_actual += int(allocation[-2])
        candidate_tail_actual += int(allocation[-1])
        unreadable_actual += int(allocation[:-2][unreadable_mask].sum())
        integration_evaluations += result.integration_evaluations
        candidate_cell_evaluations += int(result.step_diagnostics["candidate_cell_count"])
        step_rows.append({
            "event_id": str(event.event_id), "step_index": step_index,
            "n_e_surviving": surviving, **result.step_diagnostics,
            "probability_closure_error": result.closure_error,
            "probability_error_estimate": result.probability_error,
            "integration_evaluations": result.integration_evaluations,
        })
        for diagnostic in result.cell_diagnostics:
            step_cell_rows.append({
                "event_id": str(event.event_id), "step_index": step_index,
                **diagnostic,
            })
    primary_total = sum(step.cloud.n_e_primary for step in event.steps)
    surviving_total = sum(step.cloud.n_e_surviving for step in event.steps)
    if primary_total != event.primary_total or surviving_total != event.surviving_total:
        raise RuntimeError("input event totals changed during response")
    attachment_loss = primary_total - surviving_total
    if int(allocated.sum()) + outside_actual + candidate_tail_actual != surviving_total:
        raise RuntimeError("actual surviving-charge conservation failure")
    expected_outside = math.fsum(expected_outside_terms)
    expected_outside_upper = math.fsum(expected_outside_upper_terms)
    expected_candidate_tail = math.fsum(expected_candidate_tail_terms)
    expected_unreadable = math.fsum(float(value) for value in qbar[unreadable_mask])
    expected_available = math.fsum(float(value) for value in qbar[readable_mask])
    selected_mask, status, reason = _status_for_event(
        event, qbar, primary_total, config.region_fraction, cells)
    selected = np.flatnonzero(selected_mask)
    unselected_readable = readable_mask & ~selected_mask
    expected_selected = math.fsum(float(value) for value in qbar[selected_mask])
    actual_selected = int(allocated[selected_mask].sum())
    expected_unselected = math.fsum(float(value) for value in qbar[unselected_readable])
    actual_unselected = int(allocated[unselected_readable].sum())
    actual_error = (actual_selected + actual_unselected + unreadable_actual
                    + outside_actual + candidate_tail_actual + attachment_loss - primary_total)
    expected_error = (expected_selected + expected_unselected + expected_unreadable
                      + expected_outside + expected_candidate_tail + attachment_loss - primary_total)
    if actual_error != 0:
        raise RuntimeError("mutually exclusive actual charge ledger does not close")
    event_content = {
        "event": event.raw,
        "steps": [step.raw for step in event.steps],
        "response_config_sha256": config.sha256,
        "layout_sha256": layout.sha256,
        "mask_sha256": layout.mask_sha256,
        "diffusion_seed": config.diffusion_seed,
        "enc_seed": config.enc_seed,
    }
    response_id = _canonical_hash(event_content)
    channel_rows = []
    qhat0 = qhat70 = noise_sum = ehat0 = ehat70 = None
    if status == "OK":
        noises = enc_rng.normal(0.0, ENC_E_RMS, size=len(selected))
        for index, noise in zip(selected, noises):
            metadata = layout.metadata[index]
            noise = float(noise)
            noiseless = int(allocated[index])
            channel_rows.append({
                "event_id": str(event.event_id), "response_id": response_id,
                "cell_id": cells[index].cell_id,
                "channel": metadata.get("channel", cells[index].cell_id),
                "position": metadata.get("position"), "role": metadata.get("role"),
                "qbar_e": float(qbar[index]), "enc0_e": noiseless,
                "noise_e": noise, "enc70_e": noiseless + noise,
            })
        qhat0 = float(actual_selected)
        noise_sum = math.fsum(row["noise_e"] for row in channel_rows)
        qhat70 = qhat0 + noise_sum
        ehat0 = config.w_value_eV * qhat0 / 1000.0
        ehat70 = config.w_value_eV * qhat70 / 1000.0

    def fraction(value):
        return None if primary_total == 0 else value / primary_total

    record = {
        "event_id": str(event.event_id), "response_id": response_id,
        "status": status, "peak_eligible": status == "OK",
        "failure_reason": None if status == "OK" else status,
        "selection_reason": reason, "hit_count": event.hit_count,
        "edep_total_keV": event.edep_total_keV,
        "niel_total_keV": event.niel_total_keV,
        "eion_total_keV": event.eion_total_keV,
        "primary_total": primary_total, "surviving_total": surviving_total,
        "attachment_loss": attachment_loss, "M": len(selected),
        "selected_mask": selected_mask.tolist(),
        "expected_selected_e": expected_selected, "actual_selected_e": actual_selected,
        "expected_unselected_readable_e": expected_unselected,
        "actual_unselected_readable_e": actual_unselected,
        "expected_unreadable_e": expected_unreadable, "actual_unreadable_e": unreadable_actual,
        "expected_outside_e": expected_outside, "actual_outside_e": outside_actual,
        "expected_outside_lower_e": expected_outside,
        "expected_outside_upper_e": expected_outside_upper,
        "expected_candidate_tail_e": expected_candidate_tail,
        "actual_candidate_tail_e": candidate_tail_actual,
        "expected_region_available_e": expected_available,
        "qhat0": qhat0, "qhat70": qhat70, "noise_sum": noise_sum,
        "Ehat0_keV": ehat0, "Ehat70_keV": ehat70,
        "actual_conservation_error_e": actual_error,
        "expected_conservation_error_e": expected_error,
        "max_probability_closure_error": maximum_closure_error,
        "expected_integral_error_e": expected_integral_error,
        "integration_evaluations": integration_evaluations,
        "candidate_cell_evaluations": candidate_cell_evaluations,
        "layout_cell_evaluations": len(cells) * len(event.steps),
        "candidate_policy": config.candidate_policy,
        "candidate_tail_probability_tolerance": config.candidate_tail_tolerance,
        "candidate_tail_probability_upper_max": max(
            (row["candidate_tail_probability_upper"] for row in step_rows), default=0.0),
        "candidate_tail_probability_upper_sum": math.fsum(
            row["candidate_tail_probability_upper"] for row in step_rows),
        "candidate_expanded_steps": sum(row["candidate_expanded_to_full"] for row in step_rows),
        "fractions_of_primary": {
            "expected_selected": fraction(expected_selected), "actual_selected": fraction(actual_selected),
            "expected_unselected_readable": fraction(expected_unselected),
            "actual_unselected_readable": fraction(actual_unselected),
            "expected_unreadable": fraction(expected_unreadable),
            "actual_unreadable": fraction(unreadable_actual),
            "expected_outside": fraction(expected_outside), "actual_outside": fraction(outside_actual),
            "expected_outside_lower": fraction(expected_outside),
            "expected_outside_upper": fraction(expected_outside_upper),
            "expected_candidate_tail": fraction(expected_candidate_tail),
            "actual_candidate_tail": fraction(candidate_tail_actual),
            "attachment": fraction(attachment_loss),
            "expected_region_available": fraction(expected_available),
            "expected_collection_efficiency": fraction(expected_available),
            "actual_collection_efficiency": fraction(
                primary_total - outside_actual - candidate_tail_actual
                - unreadable_actual - attachment_loss),
        },
    }
    return record, channel_rows, step_rows, step_cell_rows


def _csv_value(value):
    if value is None:
        return ""
    if isinstance(value, (dict, list)):
        return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return value


def _write_csv(path: Path, fieldnames: list[str], rows: list[dict]) -> str:
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({name: _csv_value(row.get(name)) for name in fieldnames})
    return sha256_file(path)


def _git_provenance(repo_root: Path) -> dict:
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=repo_root, text=True).strip()
    status = subprocess.check_output(["git", "status", "--porcelain=v1", "--untracked-files=all"],
                                     cwd=repo_root, text=True).splitlines()
    source_names = [
        "studies/energy_resolution/offline_response.py", "studies/energy_resolution/response.py",
        "studies/energy_resolution/candidates.py", "studies/energy_resolution/geometry.py",
        "studies/energy_resolution/layout.py",
        "studies/energy_resolution/transport.py", "studies/energy_resolution/tools/run_response.py",
    ]
    return {
        "code_revision": revision,
        "dirty": bool(status),
        "status_entries": status,
        "implementation_source_sha256": {
            name: sha256_file(repo_root / name) for name in source_names},
        "note": "dirty source hashes identify this pre-review implementation; not a clean-release claim",
    }


def run_offline_response(args) -> dict:
    repo_root = Path(args.repo_root).resolve()
    config = load_response_config(args.response_config)
    layout = load_layout_bundle(args.layout, args.layout_config, args.mask)
    source_config, source_hash = read_json(args.source_config)
    if source_config.get("gas") != config.gas:
        raise ValueError("source config gas and response gas mismatch")
    source_pressure = _finite(source_config.get("gas_pressure_bar"), "source gas_pressure_bar")
    if source_pressure != float(config.transport.pressure_bar):
        raise ValueError("source pressure and synthetic response pressure mismatch")
    source_field = _finite(source_config.get("field_strength_V_per_cm"), "source field_strength_V_per_cm")
    source_run_id = _safe_id(args.source_run_id, "source_run_id")
    events, input_identities = read_input_events(
        args.run_steps, args.run_events, args.run_steps_sha256, args.run_events_sha256)
    records = []
    channel_rows = []
    step_rows = []
    step_cell_rows = []
    for event in events:
        record, channels, event_steps, event_step_cells = process_event(event, layout, config)
        records.append(record)
        channel_rows.extend(channels)
        step_rows.extend(event_steps)
        step_cell_rows.extend(event_step_cells)
    counts = {
        "requested_events": len(events), "completed_events": len(records),
        "ok_events": sum(record["status"] == "OK" for record in records),
        "zero_deposition_events": sum(record["status"] == "ZERO_DEPOSITION" for record in records),
        "zero_primary_events": sum(record["status"] == "ZERO_PRIMARY" for record in records),
        "region_unattainable_events": sum(record["status"] == "REGION_UNATTAINABLE" for record in records),
        "input_rejected_events": 0,
        "primary_total": sum(record["primary_total"] for record in records),
        "surviving_total": sum(record["surviving_total"] for record in records),
        "attachment_loss": sum(record["attachment_loss"] for record in records),
        "actual_candidate_tail": sum(record["actual_candidate_tail_e"] for record in records),
        "expected_candidate_tail_upper": math.fsum(
            record["expected_candidate_tail_e"] for record in records),
    }
    output_dir = Path(args.output_dir)
    if output_dir.exists() and any(output_dir.iterdir()):
        raise ValueError("output-dir must be new or empty")
    output_dir.mkdir(parents=True, exist_ok=True)
    event_fields = [
        "event_id", "response_id", "status", "peak_eligible", "failure_reason", "selection_reason",
        "hit_count", "edep_total_keV", "niel_total_keV", "eion_total_keV",
        "primary_total", "surviving_total", "attachment_loss", "M", "selected_mask",
        "expected_selected_e", "actual_selected_e", "expected_unselected_readable_e",
        "actual_unselected_readable_e", "expected_unreadable_e", "actual_unreadable_e",
        "expected_outside_e", "actual_outside_e", "expected_outside_lower_e",
        "expected_outside_upper_e", "expected_candidate_tail_e", "actual_candidate_tail_e",
        "expected_region_available_e", "qhat0", "qhat70", "noise_sum", "Ehat0_keV", "Ehat70_keV",
        "actual_conservation_error_e", "expected_conservation_error_e",
        "max_probability_closure_error", "expected_integral_error_e",
        "integration_evaluations", "candidate_cell_evaluations", "layout_cell_evaluations",
        "candidate_policy", "candidate_tail_probability_tolerance",
        "candidate_tail_probability_upper_max", "candidate_tail_probability_upper_sum",
        "candidate_expanded_steps", "fractions_of_primary",
    ]
    cell_fields = [
        "event_id", "response_id", "cell_id", "channel", "position", "role",
        "qbar_e", "enc0_e", "noise_e", "enc70_e",
    ]
    step_fields = [
        "event_id", "step_index", "n_e_surviving", "sigma_mm", "candidate_policy",
        "candidate_tail_probability_tolerance", "candidate_cell_count", "skipped_cell_count",
        "candidate_cell_probability_sum", "candidate_tail_probability_upper_raw",
        "candidate_tail_probability_upper", "outside_probability_allocation",
        "outside_probability_upper", "candidate_expanded_to_full", "candidate_ids_sha256",
        "probability_closure_error", "probability_error_estimate", "integration_evaluations",
    ]
    step_cell_fields = [
        "event_id", "step_index", "cell_id", "computed", "probability",
        "probability_upper_bound", "integration_error",
    ]
    events_hash = _write_csv(output_dir / "response_events.csv", event_fields, records)
    cells_hash = _write_csv(output_dir / "response_cells.csv", cell_fields, channel_rows)
    steps_hash = _write_csv(output_dir / "response_steps.csv", step_fields, step_rows)
    step_cells_hash = _write_csv(output_dir / "response_step_cells.csv", step_cell_fields, step_cell_rows)
    provenance = _git_provenance(repo_root)
    manifest = {
        "schema_version": MANIFEST_SCHEMA,
        "manifest_kind": "OFFLINE_RESPONSE_ONLY_NOT_GEANT4_RUN_MANIFEST",
        "response_id": config.response_id,
        "source_run_id": source_run_id,
        "synthetic": True,
        "source_geant4_manifest_status": "OPEN_NOT_CONSUMED",
        "inputs": {
            **input_identities,
            "source_config": {"path": str(args.source_config), "sha256": source_hash},
            "layout": {"path": str(args.layout), "sha256": layout.sha256},
            "layout_config": {"path": str(args.layout_config), "sha256": layout.config_sha256},
            "readable_mask": {"path": str(args.mask), "sha256": layout.mask_sha256},
            "response_config": {"path": str(args.response_config), "sha256": config.sha256},
            "source_field_V_per_cm": source_field,
            "response_transport_field_V_per_cm": float(config.transport.field_V_per_cm),
            "source_response_field_relation": (
                "MATCH" if source_field == float(config.transport.field_V_per_cm)
                else "SYNTHETIC_RESPONSE_TRANSPORT_NOT_SOURCE_FIELD_REPLAY"),
        },
        "layout_snapshot": {
            "layout_id": layout.values["layout_id"], "layout_type": layout.values["layout_type"],
            "cell_count": len(layout.cells), "mask_status": layout.values["readable_mask"]["status"],
            "cell_identities": [layout.metadata[index].get("channel", cell.cell_id)
                                for index, cell in enumerate(layout.cells)],
        },
        "response_config": config.values,
        "transport_sha256": _canonical_hash(config.values["transport"]),
        "W_F_ENC": {
            "w_value_eV": config.w_value_eV, "fano_factor": config.values["fano_factor"],
            "enc_e_rms": ENC_E_RMS,
            "note": "W is used only for Ehat=W*Qhat/1000; F is provenance, not redrawn",
        },
        "region_rule": {
            "fraction": config.region_fraction,
            "denominator": "per-event sum(n_e_primary)",
            "ordering": "readable qbar descending, cell_id ascending ties; minimal prefix",
            "unreachable": "REGION_UNATTAINABLE; no renormalization or peak statistic",
        },
        "candidate_rule": (
            "NONE; every layout cell is integrated for every input step"
            if config.candidate_policy == "full" else
            "BOUNDED bounding-box density*area upper bounds; expand until skipped bound <= tolerance; separate conservative tail allocation"),
        "candidate_diagnostics": {
            "policy": config.candidate_policy,
            "per_step_probability_tolerance": config.candidate_tail_tolerance,
            "bound_method": "area*exp(-distance_to_bbox^2/(2*sigma^2))/(2*pi*sigma^2)",
            "tail_assignment": "min(raw skipped bound, 1-computed candidate probability); outside is complementary lower bound",
            "outside_upper_rule": "outside_allocation + candidate_tail_upper",
            "unreadable_cells": "always integrated; candidate tail contains skipped readable cells only",
            "failure_policy": "expand candidates up to full; reject invalid closure or remaining excess tail",
            "actual_candidate_cell_evaluations": sum(
                record["candidate_cell_evaluations"] for record in records),
            "layout_cell_evaluations": sum(record["layout_cell_evaluations"] for record in records),
            "maximum_step_tail_upper": max(
                (record["candidate_tail_probability_upper_max"] for record in records), default=0.0),
        },
        "rng": {
            "diffusion": {"engine": "numpy.random.PCG64", "root_seed": config.diffusion_seed,
                          "derivation": RNG_DERIVATION},
            "enc": {"engine": "numpy.random.PCG64", "root_seed": config.enc_seed,
                    "derivation": RNG_DERIVATION},
        },
        "counts": counts,
        "event_schema_version": EVENT_SCHEMA,
        "cell_schema_version": CELL_SCHEMA,
        "step_schema_version": STEP_SCHEMA,
        "step_cell_schema_version": STEP_CELL_SCHEMA,
        "software": {
            "python": sys.executable, "python_version": platform.python_version(),
            "numpy": np.__version__, "scipy": scipy.__version__,
        },
        "provenance": provenance,
        "outputs": {
            "response_events.csv": {"sha256": events_hash, "rows": len(records)},
            "response_cells.csv": {"sha256": cells_hash, "rows": len(channel_rows)},
            "response_steps.csv": {"sha256": steps_hash, "rows": len(step_rows)},
            "response_step_cells.csv": {"sha256": step_cells_hash, "rows": len(step_cell_rows)},
        },
    }
    manifest_path = output_dir / "response_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n")
    manifest_hash = sha256_file(manifest_path)
    (output_dir / "response_manifest.sha256").write_text(f"{manifest_hash}  response_manifest.json\n")
    return {"manifest": manifest, "manifest_sha256": manifest_hash,
            "events": records, "cells": channel_rows,
            "steps": step_rows, "step_cells": step_cell_rows}
