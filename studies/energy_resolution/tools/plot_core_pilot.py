#!/usr/bin/env python3
"""Plot the actual S5 core-pilot response spectra and compact diagnostics."""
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

SHORT = {
    "A-lab-alpha-5486": "Lab α 5.486",
    "B-large-alpha-5486": "Large α 5.486",
    "C-large-electron-2457p8": "Large e 2457.8",
    "D-large-electron-2997p9": "Large e 2997.9",
    "E-large-bb0nu-Xe136": "Xe136 2β",
    "F-large-bb0nu-Se82": "Se82 2β",
}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis-dir", type=Path, required=True)
    args = parser.parse_args()
    summary = json.loads((args.analysis_dir / "summary.json").read_text())["points"]
    hashes = {}
    for row in summary:
        name = row["point_id"]
        with (args.analysis_dir / name / "response_events.csv").open(newline="") as stream:
            events = list(csv.DictReader(stream))
        eligible = [event for event in events if event["status"] == "OK"]
        fig, ax = plt.subplots(figsize=(7.2, 4.4))
        for key, color, label in [("Ehat0_keV", "#0072B2", "ENC = 0"),
                                  ("Ehat70_keV", "#D55E00", "ENC = 70 e⁻ RMS")]:
            values = np.array([float(event[key]) for event in eligible])
            if len(values):
                ax.hist(values, bins=25, histtype="stepfilled", alpha=0.45,
                        color=color, label=label)
        ax.axvline(row["Q_keV"], color="black", linestyle="--", linewidth=1.0, label="Q / Eα")
        ax.set(xlabel="Reconstructed energy (keV)", ylabel="Events / bin",
               title=f"{SHORT[name]} — ideal pilot, N={len(eligible)}/50")
        ax.legend(fontsize=8)
        ax.grid(alpha=0.2)
        fig.tight_layout()
        path = args.analysis_dir / f"spectrum-{name}.png"
        fig.savefig(path, dpi=160)
        plt.close(fig)
        hashes[path.name] = sha(path)

    labels = [SHORT[row["point_id"]] for row in summary]
    x = np.arange(len(labels))
    fig, axes = plt.subplots(2, 1, figsize=(9.0, 7.0), sharex=True)
    for ax, metric, title in [(axes[0], "R_sigma", "Gaussian-equivalent 2.355σ/mean"),
                              (axes[1], "R_FWHM", "Numeric KDE FWHM / Epeak")]:
        for offset, enc, color in [(-0.18, "ENC0", "#0072B2"), (0.18, "ENC70", "#D55E00")]:
            values = np.array([row[enc][metric] if row[enc][metric] is not None else np.nan
                               for row in summary])
            ax.bar(x + offset, values, width=0.36, color=color, label=enc)
        ax.axhline(0.01, color="black", linestyle="--", linewidth=1.0)
        ax.set_yscale("log")
        ax.set_ylabel("Relative width")
        ax.set_title(title)
        ax.grid(axis="y", alpha=0.2)
        ax.legend(fontsize=8)
    axes[1].set_xticks(x, labels, rotation=20, ha="right")
    fig.tight_layout()
    path = args.analysis_dir / "resolution-summary.png"
    fig.savefig(path, dpi=160)
    plt.close(fig)
    hashes[path.name] = sha(path)

    fig, ax = plt.subplots(figsize=(8.0, 4.6))
    means = np.array([row["M_mean"] if row["M_mean"] is not None else np.nan for row in summary])
    mins = np.array([row["M_min"] if row["M_min"] is not None else np.nan for row in summary])
    maxs = np.array([row["M_max"] if row["M_max"] is not None else np.nan for row in summary])
    ax.errorbar(x, means, yerr=[means - mins, maxs - means], fmt="o", capsize=4,
                color="#0072B2", label="Mean and min–max (OK events)")
    ax.set(xticks=x, ylabel="Selected channels M", title="Ideal-pilot channel multiplicity")
    ax.set_xticklabels(labels, rotation=20, ha="right")
    ax.grid(axis="y", alpha=0.2)
    ax.legend(fontsize=8)
    fig.tight_layout()
    path = args.analysis_dir / "channel-multiplicity.png"
    fig.savefig(path, dpi=160)
    plt.close(fig)
    hashes[path.name] = sha(path)

    fig, ax = plt.subplots(figsize=(8.0, 4.6))
    r0 = np.array([row["ENC0"]["R_sigma"] if row["ENC0"]["R_sigma"] is not None else np.nan
                   for row in summary])
    ax.bar(x, r0, color="#0072B2")
    ax.axhline(0.01, color="black", linestyle="--", label="1% target")
    for index, row in enumerate(summary):
        ax.text(index, max(r0[index] * 1.1, 0.012), f"N={row['peak_events']}",
                ha="center", fontsize=8)
    ax.set_yscale("log")
    ax.set(xticks=x, ylabel="ENC0 2.355σ/mean",
           title="Lab α → large-e/Q response: no supported α threshold")
    ax.set_xticklabels(labels, rotation=20, ha="right")
    ax.grid(axis="y", alpha=0.2)
    ax.legend(fontsize=8)
    fig.tight_layout()
    path = args.analysis_dir / "conditional-map.png"
    fig.savefig(path, dpi=160)
    plt.close(fig)
    hashes[path.name] = sha(path)
    (args.analysis_dir / "plot-hashes.json").write_text(json.dumps(hashes, indent=2) + "\n")
    print(json.dumps({"status": "PASS", "plots": len(hashes), "hashes": hashes}))


if __name__ == "__main__":
    main()
