"""Validated convex-polygon geometry and deterministic Gaussian integration.

Coordinates are mm. Polygons are strict, counter-clockwise and convex. Shared
boundary points are assigned by cell_id at layout level; Gaussian boundary
measure is zero for sigma>0. This module contains no detector transport input.
"""
from __future__ import annotations

from dataclasses import dataclass
import math
from numbers import Real
from typing import Iterable, Sequence
import warnings

import numpy as np
from scipy.integrate import IntegrationWarning, quad

from .response import _normal_cdf, _normal_interval

POINT_TOLERANCE_MM = 1e-9
SEPARATION_TOLERANCE_MM = 1e-9
PROBABILITY_CLOSURE_TOLERANCE = 1e-12


def _finite(value: Real, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, Real) or not math.isfinite(value):
        raise ValueError(f"{name} must be finite")
    return float(value)


def _cross(a: tuple[float, float], b: tuple[float, float],
           c: tuple[float, float]) -> float:
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def convex_area(vertices: Sequence[Sequence[float]]) -> float:
    twice_area = 0.0
    for index, vertex in enumerate(vertices):
        following = vertices[(index + 1) % len(vertices)]
        twice_area += float(vertex[0]) * float(following[1]) - float(following[0]) * float(vertex[1])
    return 0.5 * twice_area


@dataclass(frozen=True)
class ConvexPolygonCell:
    cell_id: str
    vertices_mm: Sequence[Sequence[float]]
    readable: bool = True

    def validate(self) -> "ConvexPolygonCell":
        if (not isinstance(self.cell_id, str) or not self.cell_id
                or self.cell_id != self.cell_id.strip()
                or any(character in self.cell_id for character in ",\n\r")):
            raise ValueError("cell_id must be nonempty, trimmed and CSV-safe")
        if not isinstance(self.readable, bool):
            raise ValueError("readable must be bool")
        if not isinstance(self.vertices_mm, Sequence) or len(self.vertices_mm) < 3:
            raise ValueError("a convex polygon requires at least three vertices")
        scale = 0.0
        cleaned = []
        for vertex in self.vertices_mm:
            if not isinstance(vertex, Sequence) or len(vertex) != 2:
                raise ValueError("each vertex must have two coordinates")
            point = (_finite(vertex[0], "vertex x"), _finite(vertex[1], "vertex y"))
            cleaned.append(point)
            scale = max(scale, abs(point[0]), abs(point[1]))
        for index, point in enumerate(cleaned):
            following = cleaned[(index + 1) % len(cleaned)]
            if math.hypot(following[0] - point[0], following[1] - point[1]) <= POINT_TOLERANCE_MM:
                raise ValueError("consecutive polygon vertices must be distinct")
        area = convex_area(cleaned)
        if not math.isfinite(area) or area <= 0.0:
            raise ValueError("polygon vertices must be finite, counter-clockwise and nondegenerate")
        tolerance = 1e-12 * max(1.0, scale * scale)
        for index, point in enumerate(cleaned):
            following = cleaned[(index + 1) % len(cleaned)]
            after = cleaned[(index + 2) % len(cleaned)]
            if _cross(point, following, after) <= tolerance:
                raise ValueError("polygon must be strictly convex without collinear consecutive edges")
        return self

    @property
    def area_mm2(self) -> float:
        self.validate()
        return convex_area(self.vertices_mm)


def clean_convex_vertices(vertices: Iterable[Sequence[float]]) -> list[tuple[float, float]]:
    """Remove clipping roundoff duplicates and collinear intermediate vertices."""
    points = [(float(vertex[0]), float(vertex[1])) for vertex in vertices]
    if not points:
        return []
    unique = []
    for point in points:
        if not unique or math.hypot(point[0] - unique[-1][0], point[1] - unique[-1][1]) > POINT_TOLERANCE_MM:
            unique.append(point)
    if len(unique) > 1 and math.hypot(unique[0][0] - unique[-1][0],
                                      unique[0][1] - unique[-1][1]) <= POINT_TOLERANCE_MM:
        unique.pop()
    changed = True
    while changed and len(unique) >= 3:
        changed = False
        for index in range(len(unique)):
            before = unique[index - 1]
            point = unique[index]
            after = unique[(index + 1) % len(unique)]
            scale = max(1.0, *(abs(value) for vertex in (before, point, after) for value in vertex))
            if abs(_cross(before, point, after)) <= 1e-12 * scale * scale:
                unique.pop(index)
                changed = True
                break
    return unique


def clip_convex(subject: Sequence[Sequence[float]],
                clip: Sequence[Sequence[float]]) -> list[tuple[float, float]]:
    """Sutherland-Hodgman intersection of two CCW convex polygons."""
    ConvexPolygonCell("subject", subject).validate()
    ConvexPolygonCell("clip", clip).validate()
    output = [(float(vertex[0]), float(vertex[1])) for vertex in subject]
    for index, edge_start in enumerate(clip):
        edge_end = clip[(index + 1) % len(clip)]
        input_points = output
        output = []
        if not input_points:
            break

        def distance(point):
            return _cross(edge_start, edge_end, point)

        start = input_points[-1]
        start_distance = distance(start)
        for end in input_points:
            end_distance = distance(end)
            start_inside = start_distance >= -POINT_TOLERANCE_MM
            end_inside = end_distance >= -POINT_TOLERANCE_MM
            if end_inside != start_inside:
                denominator = start_distance - end_distance
                if denominator != 0.0:
                    fraction = start_distance / denominator
                    output.append((start[0] + fraction * (end[0] - start[0]),
                                   start[1] + fraction * (end[1] - start[1])))
            if end_inside:
                output.append(end)
            start = end
            start_distance = end_distance
    return clean_convex_vertices(output)


def point_in_convex(x: float, y: float, cell: ConvexPolygonCell,
                    include_boundary: bool = True) -> bool:
    cell.validate()
    x = _finite(x, "x")
    y = _finite(y, "y")
    for index, start in enumerate(cell.vertices_mm):
        end = cell.vertices_mm[(index + 1) % len(cell.vertices_mm)]
        length = math.hypot(float(end[0]) - float(start[0]), float(end[1]) - float(start[1]))
        signed_distance = _cross(start, end, (x, y)) / length
        if include_boundary:
            if signed_distance < -POINT_TOLERANCE_MM:
                return False
        elif signed_distance <= POINT_TOLERANCE_MM:
            return False
    return True


def assign_point_to_cells(x: float, y: float,
                          cells: Sequence[ConvexPolygonCell]) -> tuple[np.ndarray, float]:
    """One-hot sigma=0 assignment; shared boundaries go to the smallest cell_id."""
    ids = [cell.cell_id for cell in cells]
    if not cells or len(set(ids)) != len(ids):
        raise ValueError("cells must be nonempty with unique ids")
    candidates = [cell.cell_id for cell in cells if point_in_convex(x, y, cell, True)]
    selected = min(candidates) if candidates else None
    probabilities = np.array([float(cell.cell_id == selected) for cell in cells])
    return probabilities, 1.0 - float(probabilities.sum())


def _projection(cell: ConvexPolygonCell, axis: tuple[float, float]) -> tuple[float, float]:
    values = [float(vertex[0]) * axis[0] + float(vertex[1]) * axis[1]
              for vertex in cell.vertices_mm]
    return min(values), max(values)


def _bounding_box(cell: ConvexPolygonCell) -> tuple[float, float, float, float]:
    xs = [float(vertex[0]) for vertex in cell.vertices_mm]
    ys = [float(vertex[1]) for vertex in cell.vertices_mm]
    return min(xs), max(xs), min(ys), max(ys)


def polygons_have_overlap(left: ConvexPolygonCell, right: ConvexPolygonCell) -> bool:
    """Separating-axis test for positive-area overlap; shared edges are allowed."""
    left.validate()
    right.validate()
    left_box = _bounding_box(left)
    right_box = _bounding_box(right)
    if (left_box[1] <= right_box[0] + SEPARATION_TOLERANCE_MM
            or right_box[1] <= left_box[0] + SEPARATION_TOLERANCE_MM
            or left_box[3] <= right_box[2] + SEPARATION_TOLERANCE_MM
            or right_box[3] <= left_box[2] + SEPARATION_TOLERANCE_MM):
        return False
    for polygon in (left, right):
        for index, start in enumerate(polygon.vertices_mm):
            end = polygon.vertices_mm[(index + 1) % len(polygon.vertices_mm)]
            dx = float(end[0]) - float(start[0])
            dy = float(end[1]) - float(start[1])
            length = math.hypot(dx, dy)
            axis = (-dy / length, dx / length)
            left_min, left_max = _projection(left, axis)
            right_min, right_max = _projection(right, axis)
            if (left_max <= right_min + SEPARATION_TOLERANCE_MM
                    or right_max <= left_min + SEPARATION_TOLERANCE_MM):
                return False
    return True


def validate_nonoverlap(cells: Sequence[ConvexPolygonCell],
                        pairs: Iterable[tuple[int, int]] | None = None) -> int:
    ids = [cell.cell_id for cell in cells]
    if not cells or len(set(ids)) != len(ids):
        raise ValueError("cells must be nonempty with unique ids")
    if pairs is None:
        pairs = ((left, right) for left in range(len(cells)) for right in range(left + 1, len(cells)))
    checked = 0
    for left, right in pairs:
        checked += 1
        if polygons_have_overlap(cells[left], cells[right]):
            raise ValueError(f"overlapping convex cells: {ids[left]},{ids[right]}")
    return checked


@dataclass(frozen=True)
class IntegralDiagnostics:
    probability: float
    estimated_error: float
    evaluations: int
    segments: int
    method: str
    relative_tolerance: float
    absolute_tolerance_scale: float


def integrate_gaussian_convex(
    x: float,
    y: float,
    sigma: float,
    cell: ConvexPolygonCell,
    relative_tolerance: float = 1e-10,
    absolute_tolerance_scale: float = 1e-12,
    max_subdivisions: int = 200,
) -> IntegralDiagnostics:
    """Adaptive vertical-section integration in standard-normal coordinates.

    QUADPACK integrates phi(u)*[Phi(v_upper(u))-Phi(v_lower(u))] between
    consecutive scaled vertex u values. Absolute tolerance follows a rigorous
    density*area upper bound, preserving relative accuracy in far tails.
    """
    cell.validate()
    x = _finite(x, "x")
    y = _finite(y, "y")
    sigma = _finite(sigma, "sigma")
    relative_tolerance = _finite(relative_tolerance, "relative_tolerance")
    absolute_tolerance_scale = _finite(absolute_tolerance_scale, "absolute_tolerance_scale")
    if sigma < 0 or not 0 < relative_tolerance < 1 or not 0 < absolute_tolerance_scale < 1:
        raise ValueError("sigma must be nonnegative and integration tolerances in (0,1)")
    if isinstance(max_subdivisions, bool) or not isinstance(max_subdivisions, int) or max_subdivisions < 10:
        raise ValueError("max_subdivisions must be an integer >=10")
    if sigma == 0:
        probability = float(point_in_convex(x, y, cell, True))
        return IntegralDiagnostics(probability, 0.0, 0, 0, "point-in-convex-inclusive-boundary",
                                   relative_tolerance, absolute_tolerance_scale)
    scaled = [((float(vertex[0]) - x) / sigma, (float(vertex[1]) - y) / sigma)
              for vertex in cell.vertices_mm]
    if not all(math.isfinite(value) for vertex in scaled for value in vertex):
        raise ValueError("scaled polygon coordinates exceed the finite numerical domain")
    distances = []
    for index, start in enumerate(scaled):
        end = scaled[(index + 1) % len(scaled)]
        edge_length = math.hypot(end[0] - start[0], end[1] - start[1])
        distances.append(_cross(start, end, (0.0, 0.0)) / edge_length)
    if min(distances) > 12.0:
        tail_bound = math.fsum(0.5 * math.erfc(distance / math.sqrt(2.0)) for distance in distances)
        if tail_bound <= max(1e-14, 0.01 * relative_tolerance):
            return IntegralDiagnostics(1.0, tail_bound, 0, 0,
                                       "interior-half-plane-tail-bound", relative_tolerance,
                                       absolute_tolerance_scale)

    raw_us = sorted(vertex[0] for vertex in scaled)
    ulp_tolerance = 32.0 * math.ulp(max(1.0, max(abs(value) for value in raw_us)))
    us = []
    for value in raw_us:
        if not us or value - us[-1] > ulp_tolerance:
            us.append(value)
        else:
            us[-1] = 0.5 * (us[-1] + value)
    vs = [vertex[1] for vertex in scaled]
    closest_u = us[0] if us[0] > 0 else us[-1] if us[-1] < 0 else 0.0
    closest_v = min(vs) if min(vs) > 0 else max(vs) if max(vs) < 0 else 0.0
    density_upper = math.exp(-0.5 * (closest_u**2 + closest_v**2)) / (2.0 * math.pi)
    scaled_area = cell.area_mm2 / (sigma * sigma)
    probability_upper = density_upper * scaled_area
    if not math.isfinite(probability_upper) or probability_upper < 0:
        raise ValueError("invalid integration scale")
    if probability_upper == 0.0:
        return IntegralDiagnostics(0.0, 0.0, 0, 0, "density-underflow-upper-bound",
                                   relative_tolerance, absolute_tolerance_scale)
    intervals = [(us[index], us[index + 1]) for index in range(len(us) - 1) if us[index] < us[index + 1]]
    absolute_tolerance = max(1e-300,
                             absolute_tolerance_scale * probability_upper / max(1, len(intervals)))
    total = 0.0
    error = 0.0
    evaluations = 0
    with warnings.catch_warnings():
        warnings.simplefilter("error", IntegrationWarning)
        for low, high in intervals:
            middle = 0.5 * (low + high)
            active = []
            for index, start in enumerate(scaled):
                end = scaled[(index + 1) % len(scaled)]
                if (start[0] - middle) * (end[0] - middle) < 0.0:
                    slope = (end[1] - start[1]) / (end[0] - start[0])
                    active.append((start[0], start[1], slope))
            if len(active) != 2:
                raise ValueError("convex vertical section does not have two active edges")
            active.sort(key=lambda edge: edge[1] + edge[2] * (middle - edge[0]))

            def integrand(u: float) -> float:
                lower = active[0][1] + active[0][2] * (u - active[0][0])
                upper = active[1][1] + active[1][2] * (u - active[1][0])
                return math.exp(-0.5 * u * u) / math.sqrt(2.0 * math.pi) * _normal_interval(lower, upper)

            try:
                value, estimate, info = quad(
                    integrand, low, high, epsabs=absolute_tolerance,
                    epsrel=relative_tolerance, limit=max_subdivisions, full_output=True)
            except (IntegrationWarning, ValueError) as error_value:
                raise ValueError(f"Gaussian polygon integration failed: {error_value}") from error_value
            total += float(value)
            error += float(estimate)
            evaluations += int(info["neval"])
    if not math.isfinite(total) or not math.isfinite(error) or total < -1e-12 or total > 1.0 + 1e-10:
        raise ValueError("invalid convex Gaussian probability")
    probability = min(1.0, max(0.0, total))
    return IntegralDiagnostics(probability, error, evaluations, len(intervals),
                               "scipy-quadpack-adaptive-vertical-sections",
                               relative_tolerance, absolute_tolerance_scale)


def gaussian_convex_probability(x: float, y: float, sigma: float,
                                cell: ConvexPolygonCell, **kwargs) -> float:
    return integrate_gaussian_convex(x, y, sigma, cell, **kwargs).probability


def convex_layout_probabilities(
    x: float,
    y: float,
    sigma: float,
    cells: Sequence[ConvexPolygonCell],
    **integration_kwargs,
) -> tuple[np.ndarray, float, float, float]:
    """Return cell probabilities, outside, closure residual and error estimate."""
    validate_nonoverlap(cells)
    sigma = _finite(sigma, "sigma")
    if sigma < 0:
        raise ValueError("sigma must be nonnegative")
    if sigma == 0:
        probabilities, outside = assign_point_to_cells(x, y, cells)
        return probabilities, outside, math.fsum(probabilities) + outside - 1.0, 0.0
    diagnostics = [integrate_gaussian_convex(x, y, sigma, cell, **integration_kwargs)
                   for cell in cells]
    probabilities = np.array([item.probability for item in diagnostics])
    total = math.fsum(float(value) for value in probabilities)
    raw_outside = 1.0 - total
    if raw_outside < -PROBABILITY_CLOSURE_TOLERANCE or raw_outside > 1.0 + PROBABILITY_CLOSURE_TOLERANCE:
        raise ValueError("convex cell probabilities exceed one")
    outside = min(1.0, max(0.0, raw_outside))
    closure = math.fsum([*(float(value) for value in probabilities), outside]) - 1.0
    return probabilities, outside, closure, math.fsum(item.estimated_error for item in diagnostics)
