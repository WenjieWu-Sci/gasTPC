#!/usr/bin/env python3
"""Small statistical and actual-output checks for the S5 core pilot."""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from studies.energy_resolution.pilot_response import (
    ENC, W_EV, assign_cells, respond_event, sha256,
)
from studies.energy_resolution.layout import regular_hex
from studies.energy_resolution.response import allocate_multinomial
from studies.energy_resolution.geometry import gaussian_convex_probability
from scipy.spatial import cKDTree


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis-dir", type=Path, required=True)
    args = parser.parse_args()
    checks = 0

    def check(condition, name):
        nonlocal checks
        checks += 1
        if not condition:
            raise AssertionError(name)

    row_height = 6 * math.sqrt(3)
    centers = [(0, 0), (12, 0), (6, row_height), (-6, row_height),
               (-12, 0), (-6, -row_height), (6, -row_height)]
    cells = [regular_hex(chr(ord("A") + index), center, 12)
             for index, center in enumerate(centers)]
    layout = {"cells": [cell.__dict__ for cell in cells],
              "vertices": [np.asarray(cell.vertices_mm) for cell in cells],
              "readable": np.array([True] * len(cells)),
              "tree": cKDTree(np.array(centers))}
    # Convert dataclass payloads to the minimal layout dictionaries used by the pilot.
    layout["cells"] = [{"cell_id": cell.cell_id, "center_mm": list(np.mean(cell.vertices_mm, axis=0)),
                        "channel": cell.cell_id, "position": cell.cell_id, "role": "sensitive",
                        "readable": True, "vertices_mm": cell.vertices_mm} for cell in cells]
    sigma = 3.2
    center = np.array([0.3, -0.2])
    rng = np.random.Generator(np.random.PCG64(9917))
    n = 40000
    points = rng.normal(center, sigma, size=(n, 2))
    assigned = assign_cells(points, layout)
    observed = np.array([np.count_nonzero(assigned == index) for index in range(len(cells))]
                        + [np.count_nonzero(assigned < 0)])
    probabilities = [gaussian_convex_probability(center[0], center[1], sigma, cell) for cell in cells]
    probabilities.append(1.0 - math.fsum(probabilities))
    reference_rng = np.random.Generator(np.random.PCG64(9918))
    reference = allocate_multinomial(n, probabilities, reference_rng)
    check(int(observed.sum()) == n and int(reference.sum()) == n,
          "electron-level and multinomial exact conservation")
    for index, probability in enumerate(probabilities):
        standard_error = math.sqrt(n * probability * (1.0 - probability))
        check(abs(int(observed[index]) - n * probability) <= 6 * standard_error,
              f"electron-level mean matches multinomial category {index}")
        check(abs(int(reference[index]) - n * probability) <= 6 * standard_error,
              f"reference multinomial category {index}")

    event = {"eventID": "0", "edep_total_keV": "100", "niel_total_keV": "5", "eion_total_keV": "95",
             "n_e_primary_total": "10000", "n_e_surviving_total": "10000"}
    steps = [{"eventID": "0", "x_mm": "0.3", "y_mm": "-0.2", "drift_cm": "1.0",
              "n_e_primary": "10000", "n_e": "10000"}]
    first, sparse = respond_event(event, steps, layout, 771, 991)
    replay, sparse_replay = respond_event(event, steps, layout, 771, 991)
    check(first == replay and sparse == sparse_replay, "same event and seeds replay exactly")
    check(first["conservation_error"] == 0 and first["primary"] == 10000,
          "pilot event full-primary conservation")
    changed_enc, _ = respond_event(event, steps, layout, 771, 992)
    check(changed_enc["qhat0"] == first["qhat0"] and changed_enc["M"] == first["M"]
          and changed_enc["noise_sum"] != first["noise_sum"], "ENC stream isolation")
    check(math.isclose(first["Ehat0_keV"], W_EV * first["qhat0"] / 1000.0)
          and math.isclose(first["Ehat70_keV"], W_EV * first["qhat70"] / 1000.0)
          and math.isclose(first["qhat70"], first["qhat0"] + first["noise_sum"]),
          "paired ENC and Ehat")
    zero_event = dict(event, n_e_primary_total="0", n_e_surviving_total="0", edep_total_keV="0",
                      niel_total_keV="0", eion_total_keV="0")
    zero_steps = [dict(steps[0], n_e_primary="0", n_e="0")]
    zero, _ = respond_event(zero_event, zero_steps, layout, 771, 991)
    check(zero["status"] == "ZERO_PRIMARY" and zero["qhat0"] is None,
          "zero primary is retained without peak statistic")

    edge_assignment = assign_cells(np.array([[9.0, row_height / 2.0]]), layout)
    check(edge_assignment[0] == 1, "B/C shared edge belongs to B by cell_id")
    vertex_assignment = assign_cells(np.array([[6.0, 2 * math.sqrt(3.0)]]), layout)
    check(vertex_assignment[0] == 0, "A/B/C shared vertex belongs to A by cell_id")
    clipped_cells = [
        {"cell_id": "A", "center_mm": [0, 0], "channel": "A", "position": "A",
         "role": "sensitive", "readable": True,
         "vertices_mm": [(100, 0), (101, 0), (101, 1), (100, 1)]},
        {"cell_id": "B", "center_mm": [100.2, 0.5], "channel": "B", "position": "B",
         "role": "sensitive", "readable": True,
         "vertices_mm": [(100, 1.1), (100.4, 1.1), (100.4, 1.2), (100, 1.2)]},
        {"cell_id": "C", "center_mm": [100.6, 0.5], "channel": "C", "position": "C",
         "role": "sensitive", "readable": True,
         "vertices_mm": [(100, -1.2), (100.4, -1.2), (100.4, -1.1), (100, -1.1)]},
    ]
    clipped_layout = {
        "cells": clipped_cells,
        "vertices": [np.asarray(cell["vertices_mm"], dtype=float) for cell in clipped_cells],
        "readable": np.array([True, True, True]),
        "tree": cKDTree(np.array([cell["center_mm"] for cell in clipped_cells])),
    }
    clipped_assignment = assign_cells(np.array([[100.5, 0.5]]), clipped_layout)
    check(clipped_assignment[0] == 0, "clipped edge uses full-cell fallback and returns A")
    replacement_cells = []
    shared_vertices = [(99, 0), (101, 0), (101, 1), (99, 1)]
    for cell_id, center in (("A", [0, 0]), ("B", [100.2, 0.5]), ("C", [100.6, 0.5])):
        replacement_cells.append({"cell_id": cell_id, "center_mm": center,
                                  "channel": cell_id, "position": cell_id,
                                  "role": "sensitive", "readable": True,
                                  "vertices_mm": shared_vertices})
    replacement_layout = {
        "cells": replacement_cells,
        "vertices": [np.asarray(shared_vertices, dtype=float)] * 3,
        "readable": np.array([True, True, True]),
        "tree": cKDTree(np.array([cell["center_mm"] for cell in replacement_cells])),
    }
    replacement = assign_cells(np.array([[100.5, 0.5]]), replacement_layout)
    check(replacement[0] == 0,
          "nearest non-minimum B is replaced by smaller containing A in final pass")

    summary = json.loads((args.analysis_dir / "summary.json").read_text())["points"]
    check(len(summary) == 6 and all(row["completed_events"] == 50 for row in summary),
          "all six actual pilot points contain 50 events")
    for row in summary:
        check(row["conservation_error_max"] == 0, f"actual conservation: {row['point_id']}")
        response = args.analysis_dir / row["point_id"] / "response_events.csv"
        cells_csv = args.analysis_dir / row["point_id"] / "response_cells.csv"
        check(sha256(response) == row["response_events_sha256"]
              and sha256(cells_csv) == row["response_cells_sha256"],
              f"response hashes: {row['point_id']}")
        with response.open(newline="") as stream:
            events = list(csv.DictReader(stream))
        check(len(events) == row["completed_events"], f"response rows: {row['point_id']}")
    check(all(row["ENC0"]["R_sigma"] is None or row["ENC0"]["R_sigma"] > 0.01
              for row in summary if not row["point_id"].startswith(("A-", "B-"))),
          "no supported sub-1-percent zero-noise beta result")
    result = {
        "status": "PASS", "checks": checks,
        "actual_points": len(summary), "actual_events": sum(row["completed_events"] for row in summary),
        "all_actual_conservation_errors_zero": True,
        "electron_level_reference_N": n,
        "electron_level_observed": observed.tolist(),
        "multinomial_reference": reference.tolist(),
        "probabilities": probabilities,
        "beta_alpha_threshold": "NOT_SUPPORTED: escape, region efficiency and zero-noise width exceed 1% / insufficient N",
    }
    (args.analysis_dir / "validation.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
