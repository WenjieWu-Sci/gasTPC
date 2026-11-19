#!/usr/bin/env python3
"""Compare paired 1-bar and 10-bar core-pilot deposits without transport response."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_events(path):
    with Path(path).open(newline="") as stream:
        return list(csv.DictReader(stream))


def compare_point(name, one, ten, output):
    first = read_events(one / "deposit_events.csv")
    second = read_events(ten / "deposit_events.csv")
    assert len(first) == len(second) == 50
    first = sorted(first, key=lambda row: int(row["eventID"]))
    second = sorted(second, key=lambda row: int(row["eventID"]))
    assert [row["eventID"] for row in first] == [row["eventID"] for row in second]
    config = json.loads((one / "config.json").read_text())
    ten_config = json.loads((ten / "config.json").read_text())
    assert config["random_seed"] == ten_config["random_seed"]
    assert config["ionization_seed"] == ten_config["ionization_seed"]
    q = float(config["energy_keV"])
    radius = 100.0 if name.startswith("A-") else 600.0
    active_half = 65.0 if name.startswith("A-") else 800.0
    paired = []
    exact_matches = 0
    for left, right in zip(first, second):
        kinematics_match = all(left[key] == right[key]
                               for key in ("x0_mm", "y0_mm", "z0_mm", "theta_deg", "phi_deg"))
        exact_matches += int(kinematics_match)
        row = {"event_id": int(left["eventID"]), "initial_kinematics_match": kinematics_match,
               "Edep_1bar": float(left["edep_total_keV"]),
               "Edep_10bar": float(right["edep_total_keV"]),
               "radial_escape_1bar": float(left["rmax_mm"]) >= radius - 0.1,
               "radial_escape_10bar": float(right["rmax_mm"]) >= radius - 0.1,
               "cathode_escape_1bar": float(left["zmin_mm"]) <= -active_half + 0.1,
               "cathode_escape_10bar": float(right["zmin_mm"]) <= -active_half + 0.1,
               "anode_escape_1bar": float(left["zmax_mm"]) >= active_half - 0.1,
               "anode_escape_10bar": float(right["zmax_mm"]) >= active_half - 0.1}
        paired.append(row)
    result = {"point_id": name, "N": 50, "Q_keV": q,
              "initial_kinematics_exact_match_count": exact_matches,
              "initial_kinematics_exact_match_rate": exact_matches / 50.0}
    for pressure in (1, 10):
        edep = np.array([row[f"Edep_{pressure}bar"] for row in paired])
        radial = np.array([row[f"radial_escape_{pressure}bar"] for row in paired])
        cathode = np.array([row[f"cathode_escape_{pressure}bar"] for row in paired])
        anode = np.array([row[f"anode_escape_{pressure}bar"] for row in paired])
        result[f"pressure_{pressure}bar"] = {
            "Edep_mean_keV": float(np.mean(edep)), "Edep_median_keV": float(np.median(edep)),
            "Edep_min_keV": float(np.min(edep)), "Edep_max_keV": float(np.max(edep)),
            "escape_fraction_mean": float(np.mean((q - edep) / q)),
            "full_energy_efficiency": float(np.mean(np.abs(edep - q) <= max(1.0, 0.001 * q))),
            "radial_boundary_rate": float(np.mean(radial)),
            "cathode_boundary_rate": float(np.mean(cathode)),
            "anode_boundary_rate": float(np.mean(anode)),
            "any_boundary_rate": float(np.mean(radial | cathode | anode)),
        }
    result["paired_Edep_10bar_minus_1bar_mean_keV"] = float(np.mean([
        row["Edep_10bar"] - row["Edep_1bar"] for row in paired]))
    with (output / f"paired-{name}.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(paired[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(paired)
    return result, paired


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--one-bar-root", type=Path, required=True)
    parser.add_argument("--ten-bar-root", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    if args.output_dir.exists():
        raise ValueError("output-dir must be new")
    args.output_dir.mkdir(parents=True)
    names = sorted(path.name for path in args.one_bar_root.iterdir()
                   if path.is_dir() and (path / "manifest.json").is_file())
    results = []
    fig, axes = plt.subplots(2, 3, figsize=(12, 7))
    for index, name in enumerate(names):
        result, paired = compare_point(name, args.one_bar_root / name,
                                       args.ten_bar_root / name, args.output_dir)
        results.append(result)
        ax = axes.flat[index]
        x = np.array([row["Edep_1bar"] for row in paired])
        y = np.array([row["Edep_10bar"] for row in paired])
        ax.scatter(x, y, s=12, alpha=0.7)
        maximum = max(result["Q_keV"], float(np.max(y))) * 1.03
        ax.plot([0, maximum], [0, maximum], "k--", linewidth=0.8)
        ax.set(xlabel="Edep at 1 bar (keV)", ylabel="Edep at 10 bar (keV)", title=name)
        ax.grid(alpha=0.2)
    fig.tight_layout()
    figure = args.output_dir / "paired-edep.png"
    fig.savefig(figure, dpi=160)
    plt.close(fig)
    labels = [result["point_id"].split("-")[0] for result in results]
    x = np.arange(len(results))
    fig, ax = plt.subplots(figsize=(9, 4.8))
    for offset, key, color in [(-0.18, "pressure_1bar", "#0072B2"), (0.18, "pressure_10bar", "#D55E00")]:
        ax.bar(x + offset, [result[key]["full_energy_efficiency"] for result in results],
               width=0.36, label=key, color=color)
    ax.set(xticks=x, ylim=(0, 1.05), ylabel="Gas full-energy efficiency",
           title="Paired 1-bar vs 10-bar Ar containment (50 events/point)")
    ax.set_xticklabels(labels)
    ax.grid(axis="y", alpha=0.2)
    ax.legend(fontsize=8)
    fig.tight_layout()
    rate_figure = args.output_dir / "full-energy-comparison.png"
    fig.savefig(rate_figure, dpi=160)
    plt.close(fig)
    result = {"schema": "s5b-ar10bar-deposit-comparison-v1", "ideal_pilot": True,
              "one_bar_root": str(args.one_bar_root), "ten_bar_root": str(args.ten_bar_root),
              "points": results, "same_initial_seeds": True,
              "kinematics_pairing_note": "event 0 matches exactly; later G4 RNG state is pressure-dependent, so event-ID comparison is not strict trajectory pairing",
              "figure_sha256": {"paired-edep.png": sha(figure),
                                "full-energy-comparison.png": sha(rate_figure)}}
    (args.output_dir / "paired-deposit-summary.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"status": "PASS", "points": len(results),
                      "full_energy_10bar": {row["point_id"]: row["pressure_10bar"]["full_energy_efficiency"]
                                            for row in results}}))


if __name__ == "__main__":
    main()
