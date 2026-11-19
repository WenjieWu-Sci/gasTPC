"""Conservative candidate-cell bounds for S4-2c offline response.

Skipped mass is never silently added to physical outside. Bounded mode assigns a
separate conservative candidate-tail category and a complementary lower-bound
outside category. Including every cell always reduces the skipped bound to zero.
"""
from __future__ import annotations

from dataclasses import dataclass
import hashlib
import json
import math
from typing import Sequence

import numpy as np

from .geometry import (
    ConvexPolygonCell,
    PROBABILITY_CLOSURE_TOLERANCE,
    assign_point_to_cells,
    integrate_gaussian_convex,
)


@dataclass(frozen=True)
class CloudProbabilityResult:
    probabilities: np.ndarray
    outside_allocation: float
    outside_upper: float
    candidate_tail: float
    candidate_tail_raw: float
    candidate_indices: Sequence[int]
    skipped_indices: Sequence[int]
    closure_error: float
    probability_error: float
    integration_evaluations: int
    expanded_to_full: bool
    step_diagnostics: dict
    cell_diagnostics: Sequence[dict]


def probability_upper_bound(x: float, y: float, sigma: float,
                            cell: ConvexPolygonCell) -> float:
    """Rigorous bounding-box distance*density*area upper bound for sigma>0."""
    if not math.isfinite(sigma) or sigma <= 0:
        raise ValueError("candidate probability bound requires finite sigma>0")
    xs = [float(vertex[0]) for vertex in cell.vertices_mm]
    ys = [float(vertex[1]) for vertex in cell.vertices_mm]
    dx = max(min(xs) - x, 0.0, x - max(xs))
    dy = max(min(ys) - y, 0.0, y - max(ys))
    density_upper = math.exp(-(dx * dx + dy * dy) / (2.0 * sigma * sigma)) / (
        2.0 * math.pi * sigma * sigma)
    bound = cell.area_mm2 * density_upper
    if not math.isfinite(bound) or bound < 0:
        raise ValueError("invalid candidate probability upper bound")
    return min(1.0, bound)


def _candidate_ids_hash(cell_ids: Sequence[str]) -> str:
    encoded = json.dumps(cell_ids, separators=(",", ":")).encode()
    return hashlib.sha256(encoded).hexdigest()


def _integrate_indices(x: float, y: float, sigma: float,
                       cells: Sequence[ConvexPolygonCell], indices: Sequence[int],
                       integration_kwargs: dict):
    probabilities = np.zeros(len(cells), dtype=np.float64)
    errors = np.zeros(len(cells), dtype=np.float64)
    evaluations = 0
    for index in indices:
        result = integrate_gaussian_convex(x, y, sigma, cells[index], **integration_kwargs)
        probabilities[index] = result.probability
        errors[index] = result.estimated_error
        evaluations += result.evaluations
    return probabilities, errors, evaluations


def compute_cloud_probabilities(
    x: float,
    y: float,
    sigma: float,
    cells: Sequence[ConvexPolygonCell],
    candidate_policy: str,
    candidate_tail_tolerance: float,
    integration_kwargs: dict,
) -> CloudProbabilityResult:
    """Compute full probabilities or a conservatively bounded candidate partition."""
    if candidate_policy not in {"full", "bounded"}:
        raise ValueError("candidate_policy must be full or bounded")
    if not math.isfinite(candidate_tail_tolerance) or candidate_tail_tolerance < 0:
        raise ValueError("candidate tail tolerance must be finite and nonnegative")
    if candidate_policy == "bounded" and candidate_tail_tolerance == 0:
        raise ValueError("bounded mode requires a positive candidate tail tolerance")
    if sigma == 0:
        probabilities, outside = assign_point_to_cells(x, y, cells)
        closure = math.fsum(probabilities) + outside - 1.0
        step = {
            "sigma_mm": sigma, "candidate_policy": candidate_policy,
            "candidate_tail_probability_tolerance": candidate_tail_tolerance,
            "candidate_cell_count": len(cells), "skipped_cell_count": 0,
            "candidate_cell_probability_sum": math.fsum(probabilities),
            "candidate_tail_probability_upper_raw": 0.0,
            "candidate_tail_probability_upper": 0.0,
            "outside_probability_allocation": outside,
            "outside_probability_upper": outside,
            "candidate_expanded_to_full": True,
            "candidate_ids_sha256": _candidate_ids_hash([cell.cell_id for cell in cells]),
        }
        diagnostics = [{"cell_id": cell.cell_id, "computed": True,
                        "probability": float(probabilities[index]),
                        "probability_upper_bound": None, "integration_error": 0.0}
                       for index, cell in enumerate(cells)]
        return CloudProbabilityResult(
            probabilities, outside, outside, 0.0, 0.0,
            tuple(range(len(cells))), (), closure, 0.0, 0, True, step, diagnostics)

    if candidate_policy == "full":
        indices = tuple(range(len(cells)))
        raw_tail = 0.0
        bounds = np.full(len(cells), np.nan)
    else:
        bounds = np.array([probability_upper_bound(x, y, sigma, cell) for cell in cells])
        mandatory = {index for index, cell in enumerate(cells) if not cell.readable}
        ordered = sorted((index for index in range(len(cells)) if index not in mandatory),
                         key=lambda index: (-bounds[index], cells[index].cell_id))
        selected = set(mandatory)
        skipped = set(ordered)
        raw_tail = math.fsum(float(bounds[index]) for index in skipped)
        for index in ordered:
            if raw_tail <= candidate_tail_tolerance:
                break
            selected.add(index)
            skipped.remove(index)
            raw_tail = math.fsum(float(bounds[skipped_index]) for skipped_index in skipped)
        if raw_tail > candidate_tail_tolerance:
            # This is normally reached only after numerical failure; full inclusion
            # still gives zero skipped mass and is preferred to truncating the tail.
            selected = set(range(len(cells)))
            skipped = set()
            raw_tail = 0.0
        indices = tuple(index for index in range(len(cells)) if index in selected)
        if raw_tail > candidate_tail_tolerance:
            raise ValueError("candidate tail remains above tolerance after full expansion")
    index_set = set(indices)
    skipped_indices = tuple(index for index in range(len(cells)) if index not in index_set)
    probabilities, errors, evaluations = _integrate_indices(
        x, y, sigma, cells, indices, integration_kwargs)
    computed_sum = math.fsum(float(probabilities[index]) for index in indices)
    remaining = 1.0 - computed_sum
    if remaining < -PROBABILITY_CLOSURE_TOLERANCE:
        raise ValueError("candidate probabilities exceed one")
    remaining = max(0.0, remaining)
    effective_tail = min(raw_tail, remaining)
    outside = remaining - effective_tail
    outside_upper = outside + effective_tail
    closure = computed_sum + outside + effective_tail - 1.0
    if (not math.isfinite(closure) or abs(closure) > PROBABILITY_CLOSURE_TOLERANCE
            or effective_tail > candidate_tail_tolerance
            or outside < -PROBABILITY_CLOSURE_TOLERANCE):
        raise ValueError("candidate/outside/tail partition does not close within tolerance")
    outside = max(0.0, outside)
    expanded_to_full = len(indices) == len(cells)
    step = {
        "sigma_mm": sigma, "candidate_policy": candidate_policy,
        "candidate_tail_probability_tolerance": candidate_tail_tolerance,
        "candidate_cell_count": len(indices), "skipped_cell_count": len(skipped_indices),
        "candidate_cell_probability_sum": computed_sum,
        "candidate_tail_probability_upper_raw": raw_tail,
        "candidate_tail_probability_upper": effective_tail,
        "outside_probability_allocation": outside,
        "outside_probability_upper": outside_upper,
        "candidate_expanded_to_full": expanded_to_full,
        "candidate_ids_sha256": _candidate_ids_hash([cells[index].cell_id for index in indices]),
    }
    diagnostics = []
    for index, cell in enumerate(cells):
        computed = index in index_set
        diagnostics.append({
            "cell_id": cell.cell_id, "computed": computed,
            "probability": float(probabilities[index]) if computed else None,
            "probability_upper_bound": None if candidate_policy == "full" else float(bounds[index]),
            "integration_error": float(errors[index]) if computed else None,
        })
    probability_error = math.fsum(float(errors[index]) for index in indices)
    return CloudProbabilityResult(
        probabilities, outside, outside_upper, effective_tail, raw_tail,
        indices, skipped_indices, closure, probability_error, evaluations,
        expanded_to_full, step, diagnostics)
