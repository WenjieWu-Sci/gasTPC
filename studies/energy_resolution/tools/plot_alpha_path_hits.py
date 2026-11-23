"""Summarize active-gas track lengths and simulated readable-channel multiplicities."""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from studies.energy_resolution.tools.run_core_pilot import sha256

PRESSURES = (0.5, 1, 2, 5, 10)
GASES = ("Ne", "Ar", "Xe")
SOURCES = ("assembly", "exit_5486")
FIELDS = ("fixed_E", "fixed_E_over_P")
STYLES = [dict(color="#215e85", marker="o", ls="-", ms=7, mfc="white"),
          dict(color="#bf581c", marker="x", ls="--", ms=6)]


def describe(values, name):
    q = values.quantile([0.16, 0.50, 0.84])
    return {f"{name}_{k}": float(v) for k, v in
            zip(("mean", "p16", "median", "p84"), (values.mean(), *q))}


def summarize(args):
    rows = []
    for gas in GASES:
        for bar in PRESSURES:
            point = f"{gas}-{bar:g}bar"
            for source in SOURCES:
                original = getattr(args, source) / "events" / point
                replay = args.replay / source / point
                entries = pd.read_csv(original / "deposit_entry.csv").eventID
                lengths = pd.read_csv(replay / "deposit_alpha_length.csv").set_index("eventID")
                active = lengths.loc[entries, "active_mm"]
                fields = (original, args.reduced / source / "events" / point)
                for field, directory in zip(FIELDS, fields):
                    metadata = json.loads((directory / "response-summary.json").read_text())
                    response = directory / "phase2-response.csv"
                    assert sha256(response) == metadata["output_sha256"]
                    E = 75 if field == "fixed_E" else 75 * bar
                    assert metadata.get("field_V_cm", 75) == E
                    assert metadata["gas"] == gas and metadata["pressure_bar"] == bar
                    df = pd.read_csv(response).set_index("event_id")
                    np.testing.assert_array_equal(df.index, lengths.index)
                    np.testing.assert_array_equal(df.index[df.entry_keV.notna()], entries)
                    entered = df.loc[entries]
                    hits = entered.M_hit.mask(entered.primary.eq(0), 0)
                    assert hits.isna().equals(entered.primary.lt(0))
                    hits = hits.dropna()
                    assert hits.between(0, 49).all() and (hits == hits.astype(int)).all()
                    if field == "fixed_E":
                        fixed_hits = hits
                    else:
                        np.testing.assert_array_equal(fixed_hits.index, hits.index)
                        if bar == 1:
                            np.testing.assert_array_equal(fixed_hits, hits)
                    rows.append(dict(source=source, gas=gas, pressure_bar=bar, field=field,
                                     E_V_cm=E, n_simulated=len(df), n_entered=len(active),
                                     n_valid_hits=len(hits), n_zero_hits=int(hits.eq(0).sum()),
                                     **describe(active, "active_mm"), **describe(hits, "hit_channels")))
    return pd.DataFrame(rows)


def plot(data, output, show_hits):
    nrows = 2 if show_hits else 1
    fig, axes = plt.subplots(nrows, 3, figsize=(11, 6.8 if show_hits else 4.4),
                             sharex=True, sharey=True, squeeze=False)
    quantity = "hit_channels" if show_hits else "active_mm"
    for i, row in enumerate(axes):
        for ax, gas in zip(row, GASES):
            for j, style in enumerate(STYLES):
                source = SOURCES[i if show_hits else j]
                field = FIELDS[j if show_hits else 0]
                subset = data.query("gas == @gas and source == @source and field == @field")
                x = subset.pressure_bar.to_numpy()
                y, low, high = (subset[f"{quantity}_{q}"].to_numpy() for q in ("median", "p16", "p84"))
                ax.fill_between(x, low, high, color=style["color"], alpha=.12, linewidth=0)
                ax.plot(x, y, lw=1.7, **style)
            ax.set_xscale("log")
            ax.set_xticks(PRESSURES, ["0.5", "1", "2", "5", "10"])
            ax.tick_params(axis="x", which="minor", bottom=False)
            ax.set_xlim(.43, 11.6)
            ax.grid(axis="y", color="#dfe3e5", lw=.7)
            ax.set_axisbelow(True)
            if i == 0:
                ax.set_title(gas, loc="left", weight="bold")
            if show_hits:
                ax.set_ylim(-1, 52)
                ax.set_yticks([0, 10, 20, 30, 40, 49])
            else:
                ax.set_yscale("log")
                ax.set_ylim(.35, 220)
                ax.set_yticks([.5, 1, 2, 5, 10, 20, 50, 100, 200],
                              ["0.5", "1", "2", "5", "10", "20", "50", "100", "200"])
    if show_hits:
        axes[0, 0].set_ylabel("Actual assembly\nHit channels")
        axes[1, 0].set_ylabel("5.486 MeV at bore exit\nHit channels")
        labels = ["Fixed E = 75 V/cm", "Fixed E/P = 75 V/(cm·bar)"]
    else:
        axes[0, 0].set_ylabel("Active-gas path length (mm)")
        labels = ["Actual source assembly", "5.486 MeV at bore exit"]
    title = "Readable channels receiving charge" if show_hits else "Primary α path in the active gas"
    fig.suptitle(title, x=.09, y=.97, ha="left", fontsize=18, weight="bold")
    handles = [Line2D([], [], **s) for s in STYLES]
    fig.legend(handles, labels, loc="upper left", bbox_to_anchor=(.08, .92 if show_hits else .89),
               ncol=2, frameon=False)
    fig.supxlabel("Gas pressure (bar)", y=.065)
    caption = "Median and 16th–84th event percentiles."
    caption += ("  A hit requires at least one collected electron on a readable channel."
                if show_hits else "  Both drift-field settings use the same Geant4 tracks.")
    fig.text(.09, .018, caption, fontsize=10)
    fig.subplots_adjust(left=.09, right=.985, bottom=.15 if show_hits else .21,
                        top=.80 if show_hits else .72, wspace=.10, hspace=.17)
    name = "hit-channels" if show_hits else "alpha-active-path"
    for ext in ("pdf", "png"):
        fig.savefig(output / f"{name}.{ext}", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for item in ("assembly", "exit_5486", "reduced", "replay", "output"):
        parser.add_argument(item, type=Path)
    args = parser.parse_args()
    data = summarize(args)
    args.output.mkdir(parents=True, exist_ok=True)
    data.to_csv(args.output / "alpha-path-hits.csv", index=False)
    for show_hits in (False, True):
        plot(data, args.output, show_hits)
