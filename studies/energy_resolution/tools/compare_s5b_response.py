#!/usr/bin/env python3
"""Compare 1-bar and matched-transport 10-bar pilot response summaries."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--one-bar-analysis", type=Path, required=True)
    parser.add_argument("--ten-bar-analysis", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    if args.output_dir.exists():
        raise ValueError("output-dir must be new")
    args.output_dir.mkdir(parents=True)
    one = json.loads((args.one_bar_analysis / "summary.json").read_text())["points"]
    ten = json.loads((args.ten_bar_analysis / "summary.json").read_text())["points"]
    assert [row["point_id"] for row in one] == [row["point_id"] for row in ten]
    rows = []
    for left, right in zip(one, ten):
        row = {"point_id": left["point_id"]}
        for label, source in (("1bar", left), ("10bar", right)):
            row[label] = {
                "peak_events": source["peak_events"], "full_energy_efficiency": source["full_energy_efficiency"],
                "Edep_mean_keV": source["Edep_mean_keV"], "M_mean": source["M_mean"],
                "outside_fraction_mean": source["outside_fraction_mean"],
                "unselected_fraction_ok": source["unselected_fraction_ok"],
                "R0_sigma": source["ENC0"]["R_sigma"], "R70_sigma": source["ENC70"]["R_sigma"],
                "R0_FWHM": source["ENC0"]["R_FWHM"], "R70_FWHM": source["ENC70"]["R_FWHM"],
                "E0_mean": source["ENC0"]["mean"], "E70_mean": source["ENC70"]["mean"],
            }
        row["alpha_threshold"] = None
        row["alpha_threshold_reason"] = (
            "NOT_SUPPORTED: beta full-energy efficiency <1 and/or zero-noise width >1% or insufficient N")
        rows.append(row)
    labels = [row["point_id"].split("-")[0] for row in rows]
    x = np.arange(len(rows))
    fig, axes = plt.subplots(2, 1, figsize=(9, 8), sharex=True)
    for ax, metric, title in [(axes[0], "M_mean", "Selected channel multiplicity"),
                              (axes[1], "R70_sigma", "ENC70 Gaussian-equivalent width")]:
        for offset, pressure, color in [(-0.18, "1bar", "#0072B2"), (0.18, "10bar", "#D55E00")]:
            values = np.array([row[pressure][metric] if row[pressure][metric] is not None else np.nan
                               for row in rows])
            ax.bar(x + offset, values, width=0.36, label=pressure, color=color)
        ax.set_ylabel(metric)
        ax.set_title(title)
        ax.grid(axis="y", alpha=0.2)
        ax.legend(fontsize=8)
    axes[1].set_yscale("log")
    axes[1].axhline(0.01, color="black", linestyle="--", linewidth=1.0)
    axes[1].set_xticks(x, labels)
    fig.tight_layout()
    figure = args.output_dir / "response-comparison.png"
    fig.savefig(figure, dpi=160)
    plt.close(fig)
    result = {"schema": "s5b-ar10bar-response-comparison-v1", "ideal_pilot": True,
              "points": rows,
              "figure_sha256": hashlib.sha256(figure.read_bytes()).hexdigest(),
              "one_bar_analysis": str(args.one_bar_analysis),
              "ten_bar_analysis": str(args.ten_bar_analysis)}
    (args.output_dir / "response-comparison.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"status": "PASS", "points": len(rows),
                      "alpha_threshold": None, "figure": str(figure)}))


if __name__ == "__main__":
    main()
