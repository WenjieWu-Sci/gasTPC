#!/usr/bin/env python3
"""S4-2a convex Gaussian integration and ideal-layout validation."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import platform
import subprocess
import sys

import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from studies.energy_resolution.geometry import (  # noqa: E402
    ConvexPolygonCell,
    assign_point_to_cells,
    convex_area,
    convex_layout_probabilities,
    gaussian_convex_probability,
    integrate_gaussian_convex,
    polygons_have_overlap,
    validate_nonoverlap,
)
from studies.energy_resolution.layout import (  # noqa: E402
    generate_array98,
    generate_large,
    load_mask,
    read_json,
    regular_hex,
    sha256_file,
)
from studies.energy_resolution.response import RectCell, gaussian_rect_probability  # noqa: E402


class Audit:
    def __init__(self):
        self.checks = 0
        self.rows = []

    def check(self, condition, name):
        self.checks += 1
        if not condition:
            raise AssertionError(name)

    def reject(self, function, expected, name):
        self.checks += 1
        try:
            function()
        except (ValueError, TypeError) as error:
            if expected not in str(error):
                raise AssertionError(f"{name}: wrong rejection: {error}") from error
        else:
            raise AssertionError(f"{name}: not rejected")

    def row(self, category, name, observed, expected=None, tolerance=None):
        self.rows.append({"category": category, "metric": name, "observed": observed,
                          "expected": expected, "tolerance": tolerance})


def polygon_from_payload(payload):
    return ConvexPolygonCell(payload["cell_id"], payload["vertices_mm"], payload["readable"])


def rotate(point, angle):
    c = math.cos(angle)
    s = math.sin(angle)
    return [c * point[0] - s * point[1], s * point[0] + c * point[1]]


def grid_probability(cell, center, sigma, count):
    vertices = np.asarray(cell.vertices_mm, dtype=float)
    xmin, ymin = np.min(vertices, axis=0)
    xmax, ymax = np.max(vertices, axis=0)
    xs = np.linspace(xmin, xmax, count + 1)
    ys = np.linspace(ymin, ymax, count + 1)
    dx = (xmax - xmin) / count
    dy = (ymax - ymin) / count
    x = 0.5 * (xs[:-1] + xs[1:])[:, None]
    y = 0.5 * (ys[:-1] + ys[1:])[None, :]
    mask = np.ones((count, count), dtype=bool)
    for index, start in enumerate(vertices):
        end = vertices[(index + 1) % len(vertices)]
        cross = (end[0] - start[0]) * (y - start[1]) - (end[1] - start[1]) * (x - start[0])
        mask &= cross >= 0.0
    density = np.exp(-0.5 * ((x - center[0])**2 + (y - center[1])**2) / sigma**2) / (
        2.0 * math.pi * sigma**2)
    return float(np.sum(density[mask]) * dx * dy)


def mc_probability(cell, center, sigma, sample_count, seed):
    rng = np.random.Generator(np.random.PCG64(seed))
    vertices = np.asarray(cell.vertices_mm, dtype=float)
    accepted = 0
    chunk_size = 250000
    for start in range(0, sample_count, chunk_size):
        size = min(chunk_size, sample_count - start)
        points = rng.normal(center, sigma, size=(size, 2))
        inside = np.ones(size, dtype=bool)
        for index, edge_start in enumerate(vertices):
            edge_end = vertices[(index + 1) % len(vertices)]
            cross = ((edge_end[0] - edge_start[0]) * (points[:, 1] - edge_start[1])
                     - (edge_end[1] - edge_start[1]) * (points[:, 0] - edge_start[0]))
            inside &= cross >= 0.0
        accepted += int(np.count_nonzero(inside))
    return accepted / sample_count, math.sqrt((accepted / sample_count) * (1.0 - accepted / sample_count)
                                               / sample_count)


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--array98-layout", type=Path, required=True)
    parser.add_argument("--large-layout", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--mc-samples", type=int, default=1000000)
    args = parser.parse_args()
    if args.mc_samples < 100000:
        raise ValueError("at least 100000 independent MC samples are required")
    if args.work_dir.exists() and any(args.work_dir.iterdir()):
        raise RuntimeError("work-dir must be new or empty")
    args.work_dir.mkdir(parents=True, exist_ok=True)
    audit = Audit()
    array98 = json.loads(args.array98_layout.read_text())
    large = json.loads(args.large_layout.read_text())
    array98_cells = [polygon_from_payload(cell) for cell in array98["cells"]]
    large_cells = [polygon_from_payload(cell) for cell in large["cells"]]

    rectangle = ConvexPolygonCell("rectangle", [(-1.2, -0.7), (2.3, -0.7),
                                                (2.3, 1.8), (-1.2, 1.8)])
    reference = RectCell("rectangle", -1.2, 2.3, -0.7, 1.8)
    maximum_rectangle_error = 0.0
    for x, y, sigma in [(0, 0, 0.7), (1, -0.2, 1.3), (-3, 2, 0.4),
                        (4, -4, 2.0), (8, 0, 1.0), (-8, 0, 1.0), (0.2, 0.3, 0.05)]:
        observed = gaussian_convex_probability(x, y, sigma, rectangle)
        expected = gaussian_rect_probability(x, y, sigma, reference)
        maximum_rectangle_error = max(maximum_rectangle_error, abs(observed - expected))
    audit.check(maximum_rectangle_error <= 1e-11, "convex rectangle matches S4-1 analytic CDF")
    audit.row("integration", "rectangle_max_abs_error", maximum_rectangle_error, 0.0, 1e-11)

    hexagon = regular_hex("hex", [0, 0], 12.0)
    center = [1.7, -0.8]
    sigma = 3.2
    base = gaussian_convex_probability(center[0], center[1], sigma, hexagon)
    maximum_rotation_error = 0.0
    for index in range(6):
        angle = index * math.pi / 3.0
        rotated = ConvexPolygonCell("rotated", [rotate(vertex, angle) for vertex in hexagon.vertices_mm])
        rotated_center = rotate(center, angle)
        observed = gaussian_convex_probability(rotated_center[0], rotated_center[1], sigma, rotated)
        maximum_rotation_error = max(maximum_rotation_error, abs(observed - base))
    audit.check(maximum_rotation_error <= 2e-11, "hexagon 60-degree rotation covariance")
    audit.row("integration", "rotation_max_abs_error", maximum_rotation_error, 0.0, 2e-11)
    translated = ConvexPolygonCell("translated", [[v[0] + 7.0, v[1] - 4.0]
                                                  for v in hexagon.vertices_mm])
    translated_p = gaussian_convex_probability(center[0] + 7.0, center[1] - 4.0, sigma, translated)
    audit.check(abs(translated_p - base) <= 2e-11, "hexagon translation invariance")
    scaled = ConvexPolygonCell("scaled", [[10 * v[0], 10 * v[1]] for v in hexagon.vertices_mm])
    scaled_p = gaussian_convex_probability(10 * center[0], 10 * center[1], 10 * sigma, scaled)
    audit.check(abs(scaled_p - base) <= 2e-11, "hexagon scaling invariance")
    audit.row("integration", "translation_abs_error", abs(translated_p - base), 0.0, 2e-11)
    audit.row("integration", "scaling_abs_error", abs(scaled_p - base), 0.0, 2e-11)

    coarse = integrate_gaussian_convex(center[0], center[1], sigma, hexagon,
                                       relative_tolerance=1e-6, absolute_tolerance_scale=1e-8)
    fine = integrate_gaussian_convex(center[0], center[1], sigma, hexagon,
                                     relative_tolerance=1e-12, absolute_tolerance_scale=1e-14)
    audit.check(abs(coarse.probability - fine.probability) <= 1e-7,
                "adaptive integration tolerance convergence")
    audit.row("integration", "adaptive_refinement_abs_difference",
              abs(coarse.probability - fine.probability), 0.0, 1e-7)
    grid_counts = [500, 1000, 2000]
    grid_values = [grid_probability(hexagon, center, sigma, count) for count in grid_counts]
    grid_differences = [abs(grid_values[index + 1] - grid_values[index]) for index in range(2)]
    audit.check(grid_differences[1] < grid_differences[0], "independent midpoint grid converges")
    grid_error = abs(grid_values[-1] - fine.probability)
    grid_tolerance = max(5e-5, 4.0 * grid_differences[-1])
    audit.check(grid_error <= grid_tolerance, "adaptive hex integral agrees with independent grid")
    for count, value in zip(grid_counts, grid_values):
        audit.row("integration", f"midpoint_grid_{count}", value, fine.probability)
    audit.row("integration", "finest_grid_abs_error", grid_error, 0.0, grid_tolerance)
    mc, mc_se = mc_probability(hexagon, center, sigma, args.mc_samples, 81923)
    mc_z = abs(mc - fine.probability) / mc_se
    audit.check(mc_z <= 4.0, "adaptive hex integral agrees with independent MC within 4SE")
    audit.row("integration", "mc_probability", mc, fine.probability, 4.0 * mc_se)
    audit.row("integration", "mc_abs_standard_errors", mc_z, 0.0, 4.0)

    far = integrate_gaussian_convex(96.0, 0.0, 12.0, hexagon,
                                    relative_tolerance=1e-12, absolute_tolerance_scale=1e-14)
    far_opposite = integrate_gaussian_convex(-96.0, 0.0, 12.0, hexagon,
                                             relative_tolerance=1e-12, absolute_tolerance_scale=1e-14)
    audit.check(far.probability > 0 and abs(far.probability - far_opposite.probability)
                <= 1e-10 * far.probability, "far-tail nonzero and reflection symmetric")
    far_coarse = integrate_gaussian_convex(96.0, 0.0, 12.0, hexagon,
                                           relative_tolerance=1e-7, absolute_tolerance_scale=1e-9)
    far_relative_difference = abs(far_coarse.probability - far.probability) / far.probability
    audit.check(far_relative_difference <= 1e-6, "far-tail refinement convergence")
    audit.row("integration", "eight_sigma_hex_probability", far.probability)
    audit.row("integration", "far_tail_refinement_relative_difference",
              far_relative_difference, 0.0, 1e-6)
    tiny = integrate_gaussian_convex(0, 0, 1e-3, hexagon)
    audit.check(tiny.method == "interior-half-plane-tail-bound" and tiny.probability == 1.0
                and tiny.estimated_error <= 1e-14, "small-sigma rigorous interior tail bound")
    audit.check(gaussian_convex_probability(0, 0, 0, hexagon) == 1.0,
                "sigma=0 interior point")
    audit.check(gaussian_convex_probability(100, 0, 0, hexagon) == 0.0,
                "sigma=0 exterior point")
    audit.check(gaussian_convex_probability(6, 0, 0, hexagon) == 1.0,
                "standalone sigma=0 boundary is included")

    left = regular_hex("A", [0, 0], 12.0)
    right = regular_hex("B", [12, 0], 12.0)
    upper = regular_hex("C", [6, 6 * math.sqrt(3.0)], 12.0)
    triple = [left, right, upper]
    audit.check(not polygons_have_overlap(left, right) and not polygons_have_overlap(left, upper),
                "shared hex edges/vertices have no positive-area overlap")
    assignment, outside = assign_point_to_cells(6.0, 0.0, triple)
    audit.check(assignment.tolist() == [1.0, 0.0, 0.0] and outside == 0.0,
                "shared edge belongs to lexicographically smallest cell_id")
    vertex_assignment, vertex_outside = assign_point_to_cells(6.0, 2 * math.sqrt(3.0), triple)
    audit.check(vertex_assignment.tolist() == [1.0, 0.0, 0.0] and vertex_outside == 0.0,
                "three-cell shared vertex has exactly one owner")
    p, out, closure, error = convex_layout_probabilities(0, 0, 3.2, triple)
    audit.check(abs(math.fsum(p) + out - 1.0) <= 1e-12 and abs(closure) <= 1e-12,
                "convex cells plus outside close probability")
    audit.row("integration", "three_cell_outside", out)
    audit.row("integration", "three_cell_error_estimate", error)
    far_p, far_out, _, _ = convex_layout_probabilities(1000, 1000, 3.2, triple)
    audit.check(math.fsum(far_p) == 0.0 and far_out == 1.0, "far outside is fully accounted")

    invalid_polygons = [
        [[0, 0], [1, 1], [1, 0], [0, 1]],
        [[0, 0], [0, 1], [1, 1], [1, 0]],
        [[0, 0], [1, 0], [2, 0], [0, 1]],
        [[0, 0], [1, 0], [1, 1], [float("nan"), 1]],
    ]
    for vertices in invalid_polygons:
        audit.reject(lambda vertices=vertices: ConvexPolygonCell("bad", vertices).validate(),
                     "", "invalid convex polygon")
    for bad_sigma in (-1.0, float("nan"), float("inf")):
        audit.reject(lambda bad_sigma=bad_sigma: gaussian_convex_probability(0, 0, bad_sigma, hexagon),
                     "", "invalid sigma")
    audit.reject(lambda: validate_nonoverlap([left, regular_hex("B", [0.1, 0], 12)]),
                 "overlapping", "positive-area overlap rejected")

    audit.check(array98["summary"]["cell_count"] == 98 and len(array98_cells) == 98,
                "98 layout cell count")
    audit.check(array98["summary"]["role_counts"] == {"sensitive": 49, "veto": 49},
                "98 role identities preserved")
    with (ROOT / "studies/alpha_array/config/array_98ch.csv").open(newline="") as stream:
        source_rows = list(csv.DictReader(line for line in stream if not line.startswith("#")))
    audit.check(all(cell["channel"] == row["channel"] and cell["position"] == row["position"]
                    and cell["role"] == row["role"]
                    and cell["raw_center_mm"] == [float(row["x_mm"]), float(row["y_mm"])]
                    for cell, row in zip(array98["cells"], source_rows)),
                "all 98 channel/position/raw-coordinate/role rows preserved in source order")
    audit.check(array98["readable_mask"]["status"] == "IDEAL_TEST_NOT_VERIFIED_HARDWARE"
                and array98["summary"]["ideal_test_readable_count"] == 98,
                "98 readability comes from named ideal mask, not role")
    audit.check(array98["summary"]["source_csv_sha256"] ==
                "dbb3af3a6cd57e80116409f19af58326a25fa53da88a40d13f9b71c59852ad17",
                "98 source CSV content hash retained")
    audit.check(array98["summary"]["max_raw_to_nominal_residual_mm"] < 0.001,
                "raw versus ideal lattice residual is sub-micron")
    audit.check(validate_nonoverlap(array98_cells) == 4753, "all 98 cell pairs are nonoverlapping")
    audit.check(abs(math.fsum(cell.area_mm2 for cell in array98_cells)
                    - array98["summary"]["cell_area_sum_mm2"]) < 1e-8,
                "98 area sum recomputation")
    center98 = array98["cells"][0]["center_mm"]
    p98, out98, closure98, _ = convex_layout_probabilities(center98[0], center98[1], 0.0, array98_cells)
    audit.check(int(p98.sum()) == 1 and p98[0] == 1.0 and out98 == 0.0 and closure98 == 0.0,
                "98 sigma=0 center assignment and outside closure")
    p98_diffuse, out98_diffuse, closure98_diffuse, _ = convex_layout_probabilities(0, 0, 3.0, array98_cells)
    audit.check(abs(closure98_diffuse) <= 1e-12 and 0 <= out98_diffuse < 1,
                "98 diffuse cell plus outside closure, including zero-loss limit")
    audit.row("layout98", "central_diffuse_outside", out98_diffuse)
    audit.check(assign_point_to_cells(1000, 1000, array98_cells)[1] == 1.0,
                "98 unconfirmed lateral gas boundary is not silently filled")

    mask_path = ROOT / "studies/energy_resolution/config/readable_mask_ideal_98_all.json"
    config_path = ROOT / "studies/energy_resolution/config/layout_98_ideal.json"
    _, config_hash = read_json(config_path)
    mask_value, _ = read_json(mask_path)
    wrong_hash = dict(mask_value, layout_config_sha256="0" * 64)
    wrong_hash_path = args.work_dir / "wrong-hash-mask.json"
    write_json(wrong_hash_path, wrong_hash)
    audit.reject(lambda: load_mask(wrong_hash_path, config_hash), "different layout config hash",
                 "mask layout hash mismatch")
    unknown_mode = dict(mask_value, selection={"mode": "role_sensitive"})
    unknown_mode_path = args.work_dir / "unknown-mode-mask.json"
    write_json(unknown_mode_path, unknown_mode)
    audit.reject(lambda: load_mask(unknown_mode_path, config_hash), "unknown mask selection mode",
                 "role cannot silently become readability")
    missing = dict(mask_value)
    missing["selection"] = {"mode": "explicit", "entries": dict(mask_value["selection"]["entries"])}
    missing["selection"]["entries"].popitem()
    missing_path = args.work_dir / "missing-channel-mask.json"
    write_json(missing_path, missing)
    audit.reject(lambda: generate_array98(config_path, missing_path, ROOT), "mask channel mismatch",
                 "missing mask channel rejected")
    duplicate_path = args.work_dir / "duplicate-mask.json"
    duplicate_path.write_text('{"schema_version":"readable-mask-v1","schema_version":"readable-mask-v1"}\n')
    audit.reject(lambda: read_json(duplicate_path), "duplicate JSON key", "duplicate JSON key rejected")
    all_false = dict(mask_value)
    all_false["mask_id"] = "ideal-test-98-none-readable"
    all_false["selection"] = {"mode": "explicit", "entries": {
        channel: False for channel in mask_value["selection"]["entries"]}}
    all_false_path = args.work_dir / "all-false-mask.json"
    write_json(all_false_path, all_false)
    false_layout = generate_array98(config_path, all_false_path, ROOT)
    audit.check(false_layout["summary"]["ideal_test_readable_count"] == 0
                and false_layout["summary"]["role_counts"] == {"sensitive": 49, "veto": 49},
                "mask is independent of sensitive/veto labels")
    base98_config, _ = read_json(config_path)
    bad_source_config = dict(base98_config, source_sha256="0" * 64)
    bad_source_path = args.work_dir / "bad-source-config.json"
    write_json(bad_source_path, bad_source_config)
    _, bad_source_hash = read_json(bad_source_path)
    bad_source_mask = dict(mask_value, layout_config_sha256=bad_source_hash)
    bad_source_mask_path = args.work_dir / "bad-source-mask.json"
    write_json(bad_source_mask_path, bad_source_mask)
    audit.reject(lambda: generate_array98(bad_source_path, bad_source_mask_path, ROOT),
                 "content hash mismatch", "source CSV content hash mismatch rejected")

    audit.check(large["summary"]["cell_count"] == len(large_cells) == 9271,
                "large nominal cell count")
    audit.check(large["summary"]["edge_clipped_cell_count"] == 420,
                "large nominal edge-cell count")
    audit.check(len({(cell["lattice_q"], cell["lattice_r"]) for cell in large["cells"]}) == 9271,
                "large axial cell identities unique")
    large_indices = {(cell["lattice_q"], cell["lattice_r"]): index
                     for index, cell in enumerate(large["cells"])}
    large_pairs = []
    for index, cell in enumerate(large["cells"]):
        for dq, dr in ((1, 0), (0, 1), (1, -1)):
            other = large_indices.get((cell["lattice_q"] + dq, cell["lattice_r"] + dr))
            if other is not None:
                large_pairs.append((index, other))
    audit.check(validate_nonoverlap(large_cells, large_pairs) == 27462,
                "all large-cell lattice neighbors independently rechecked for nonoverlap")
    active_area = (0.5 * large["summary"]["boundary_segments"]
                   * (large["summary"]["diameter_mm"] / 2.0)**2
                   * math.sin(2.0 * math.pi / large["summary"]["boundary_segments"]))
    audit.check(abs(active_area - large["summary"]["active_polygon_area_mm2"]) < 1e-7,
                "independent active polygon area formula")
    large_area_sum = math.fsum(cell.area_mm2 for cell in large_cells)
    audit.check(abs(large_area_sum - active_area) < 1e-6, "large coverage recomputation closes")
    audit.check(all(cell.area_mm2 <= large["summary"]["nominal_hex_area_mm2"] + 1e-8
                    for cell in large_cells), "clipping never increases cell area")
    audit.row("large", "coverage_residual_mm2", large_area_sum - active_area, 0.0, 1e-6)
    audit.row("large", "coverage_fraction_of_circle", large_area_sum / (math.pi * 600.0**2))
    center_large, outside_large = assign_point_to_cells(0, 0, large_cells)
    audit.check(int(center_large.sum()) == 1 and outside_large == 0.0,
                "large sigma=0 center covered exactly once")
    _, outside_far_large = assign_point_to_cells(601, 0, large_cells)
    audit.check(outside_far_large == 1.0, "large outside active circle is explicit")
    edge_payload = next(cell for cell in large["cells"] if cell["edge_clipped"])
    edge_cell = polygon_from_payload(edge_payload)
    edge_integral = integrate_gaussian_convex(600, 0, 3.0, edge_cell)
    audit.check(0 <= edge_integral.probability <= 1 and math.isfinite(edge_integral.estimated_error),
                "representative clipped edge Gaussian integral is bounded")

    sensitivity = []
    base_config, _ = read_json(ROOT / "studies/energy_resolution/config/layout_large_ideal.json")
    for segments in [512, 1024, 2048]:
        config = dict(base_config, boundary_segments=segments,
                      layout_id=f"large-1200mm-ideal-12mm-hex-inscribed{segments}-validation")
        config_path_variant = args.work_dir / f"large-{segments}.json"
        write_json(config_path_variant, config)
        _, variant_hash = read_json(config_path_variant)
        mask = {
            "schema_version": "readable-mask-v1", "mask_id": f"ideal-test-large-{segments}",
            "status": "IDEAL_TEST_NOT_VERIFIED_HARDWARE", "synthetic": True,
            "layout_config_sha256": variant_hash, "selection": {"mode": "all"},
        }
        mask_path_variant = args.work_dir / f"large-{segments}-mask.json"
        write_json(mask_path_variant, mask)
        result = generate_large(config_path_variant, mask_path_variant)
        sensitivity.append(result["summary"])
    sensitivity.append(large["summary"])
    deficits = [item["inscribed_polygon_area_deficit_fraction"] for item in sensitivity]
    sags = [item["maximum_radial_sag_mm"] for item in sensitivity]
    audit.check(all(deficits[index] > deficits[index + 1] for index in range(3))
                and all(sags[index] > sags[index + 1] for index in range(3)),
                "inscribed-circle boundary refinement is monotonic")
    ratios = [deficits[index] / deficits[index + 1] for index in range(3)]
    audit.check(all(abs(ratio - 4.0) < 0.01 for ratio in ratios),
                "circle polygon area deficit has second-order refinement")
    for item in sensitivity:
        audit.row("boundary_sensitivity", f"segments_{item['boundary_segments']}_deficit",
                  item["inscribed_polygon_area_deficit_fraction"])
        audit.row("boundary_sensitivity", f"segments_{item['boundary_segments']}_cells",
                  item["cell_count"])
    audit.row("boundary_sensitivity", "deficit_refinement_ratios", ratios, [4.0, 4.0, 4.0])

    fields = ["category", "metric", "observed", "expected", "tolerance"]
    with (args.work_dir / "validation-summary.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(audit.rows)
    result = {
        "schema": "s4-2a-layout-geometry-validation-v1",
        "status": "PASS",
        "stage_status": "PENDING_INDEPENDENT_KIMI_REVIEW",
        "checks": audit.checks,
        "scope": "ideal layouts and convex integration only; no physical events, 12-point transport or extrapolation",
        "integration": {
            "method": "standard-normal vertical sections with SciPy QUADPACK adaptive Gauss-Kronrod",
            "rectangle_max_abs_error": maximum_rectangle_error,
            "rotation_max_abs_error": maximum_rotation_error,
            "adaptive_refinement_abs_difference": abs(coarse.probability - fine.probability),
            "grid_counts": grid_counts,
            "grid_probabilities": grid_values,
            "finest_grid_abs_error": grid_error,
            "mc_samples": args.mc_samples,
            "mc_probability": mc,
            "mc_standard_error": mc_se,
            "mc_abs_standard_errors": mc_z,
            "eight_sigma_hex_probability": far.probability,
            "far_tail_refinement_relative_difference": far_relative_difference,
        },
        "layouts": {
            "array98": {"sha256": sha256_file(args.array98_layout), **array98["summary"]},
            "large": {"sha256": sha256_file(args.large_layout), **large["summary"]},
            "boundary_sensitivity": sensitivity,
        },
        "environment": {
            "python": sys.executable, "python_version": platform.python_version(),
            "numpy": np.__version__, "scipy": scipy.__version__, "platform": platform.platform(),
        },
        "code_revision_at_test": subprocess.check_output(["git", "rev-parse", "HEAD"],
                                                         cwd=ROOT, text=True).strip(),
        "new_geant4_events": 0,
        "real_transport_consumed": False,
        "real_hardware_mask_or_lateral_boundary_claimed": False,
        "metrics": audit.rows,
    }
    (args.work_dir / "validation.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({
        "status": "PASS", "checks": audit.checks,
        "rectangle_max_error": maximum_rectangle_error,
        "grid_error": grid_error, "mc_z": mc_z,
        "array98_cells": len(array98_cells), "large_cells": len(large_cells),
        "boundary_deficit_ratios": ratios,
        "work_dir": str(args.work_dir),
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
