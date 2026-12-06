"""Compare 98-pad charge distributions using the paired incident-alpha samples."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import FuncFormatter, MultipleLocator
import numpy as np
import pandas as pd

GROUPS = ("Spectrum pads (25)", "Other sensitive pads (24)", "Other bonded pads (49)")
COLORS = ("#bd3733", "#326caa", "#ca981d")
SOURCES = {"assembly": "Actual source assembly", "exit_5486": "5.486 MeV at bore exit"}
FIELDS = (60, 100, 150, 200)
MASK = Path(__file__).resolve().parents[1] / "diagnostics/alpha-red-frame/channels.csv"


def ordered_layout():
    layout = pd.read_csv(MASK).set_index("channel")
    assert len(layout) == 98 and layout.index.is_unique
    layout["group"] = np.select([layout.red_frame, layout.readable], [0, 1], 2)
    assert layout.groupby("group").size().tolist() == [25, 24, 49]
    xy = layout[["x_mm", "y_mm"]]
    axis = xy.loc["ADC7-IN15"] - xy.loc["ADC5-IN3"]
    unit = axis.to_numpy() / np.linalg.norm(axis)
    layout["along"] = xy @ unit
    layout["across"] = (xy @ [-unit[1], unit[0]]).round(3)
    return layout.sort_values(["group", "across", "along"])


def load_counts(path, layout):
    with np.load(path) as data:
        labels = pd.Index(data["channel"].astype(str))
        counts = data["pad_counts"]
        assert labels.is_unique and set(labels) == set(layout.index)
        assert counts.shape == (10000, 98) and counts.dtype.kind in "iu"
        assert len(np.unique(data["event_id"])) == len(counts) and counts.min() >= 0
        ordered = counts[:, labels.get_indexer(layout.index)]
        primary = data["primary"]
        assert np.all(primary >= 0) and np.array_equal(primary, ordered.sum(axis=1) + data["outside"])
        positive = primary > 0
        leakage = ordered[positive][:, ~layout.readable].sum(axis=1) / primary[positive]
        return ordered, 100 * np.percentile(leakage, [16, 50, 84])


def draw_panel(fig, block, counts, layout, group, ymax, bin_width=500, tick_step=None):
    grid = block.subgridspec(3, 1, height_ratios=[4.4, .7, .8], hspace=.15)
    ax = fig.add_subplot(grid[0])
    occ = fig.add_subplot(grid[1], sharex=ax)
    labels = fig.add_subplot(grid[2], sharex=ax)
    labels.set_axis_off()
    color = COLORS[group]
    edges = np.arange(0, ymax + bin_width, bin_width)
    for i, (channel, values) in enumerate(zip(layout.index, counts.T)):
        hits = values[values > 0]
        occ.bar(i, 100 * len(hits) / len(values), width=.64, color=color)
        value = "—"
        if len(hits):
            density, _ = np.histogram(hits, bins=edges)
            assert density.sum() == len(hits)
            first, last = np.flatnonzero(density)[[0, -1]]
            width = .42 * density[first:last+1] / density.max()
            ax.stairs(i + width, edges[first:last+2], baseline=i-width, orientation="horizontal",
                      fill=True, color=color, alpha=.85, linewidth=0)
            median = np.median(hits)
            value = f"{median:,.1f}".removesuffix(".0")
            ax.plot(i, median, ".", color="#17212a", ms=3)
        labels.text(i, .68, channel.replace("ADC","").replace("-IN","/"), ha="center", fontsize=8.5)
        labels.text(i, .09, value, ha="center", fontsize=8.5)
    for y, title in [(.68, "ADC/IN"), (.09, "Median (e⁻)")]:
        labels.text(-.65, y, title, ha="right", fontsize=8.5)
    ax.set_title(GROUPS[group], color=color, fontsize=12, loc="left", weight="bold", pad=4)
    ax.set_xlim(-.6, len(layout)-.4)
    ax.set_ylim(0, ymax)
    ax.yaxis.set_major_locator(MultipleLocator(tick_step or (40000 if ymax>120000 else 20000)))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x/1000:g}k" if x else "0"))
    ax.axhline(40000, color="#373c40", lw=1.05, ls="--", zorder=3)
    ax.set_ylabel("Charge (e⁻)")
    ax.grid(axis="y", color="#c9ced3", alpha=.5, linewidth=.6)
    occ.set_ylabel("Hit %", fontsize=9)
    occ.set_ylim(0, 105)
    occ.set_yticks([0, 100])
    for axis in (ax, occ):
        axis.tick_params(axis="x", bottom=False, labelbottom=False)
        axis.spines[["top","right"]].set_visible(False)


def make_page(gas, bar, field, source, counts, layout, leak, ymax):
    fig = plt.figure(figsize=(15.5, 9.4))
    grid = fig.add_gridspec(2, 1, left=.087, right=.982, top=.835, bottom=.076, hspace=.25)
    for group in (0, 1):
        keep = layout.group == group
        draw_panel(fig, grid[group], counts[:, keep], layout[keep], group, ymax)
    fig.suptitle(f"{gas}/CO₂ (90:10)    {round(1000*bar)} mbar    {field} V/cm",
                 x=.055, y=.975, ha="left", fontsize=20, weight="bold")
    fig.text(.982, .95, SOURCES[source], ha="right", fontsize=14)
    fig.text(.055, .904, "Leakage to the other 49 bonded pads  ·  "
             f"median {leak[1]:g}%   (16th–84th percentiles: {leak[0]:g}%–{leak[2]:g}%)",
             fontsize=13)
    fig.text(.055, .866, "Leakage denominator: all primary electrons per event.    "
             "Dashed line: 40,000 e⁻ channel range.    Charge shown before clipping.", fontsize=10)
    fig.text(.055, .025, "Violins and printed medians use positive charges. A dash means zero hits.  "
             "Hit fraction uses all 10,000 entries; leakage requires positive primary charge.", fontsize=10)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Parent of pads/assembly and pads/exit_5486")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    layout = ordered_layout()
    limits = {}
    for gas in ("Ne", "Ar"):
        largest = 40000
        for source in SOURCES:
            for file in (args.root/"pads"/source).glob(f"{gas}-*bar-*Vcm.npz"):
                with np.load(file) as data:
                    largest = max(largest, data["pad_counts"][:, data["readable"]].max())
        limits[gas] = 20000 * (int(largest)//20000 + 1)
    rows = []
    for source in SOURCES:
        with PdfPages(args.output/f"alpha-pad-violins-{source}.pdf") as pdf:
            for gas in ("Ne", "Ar"):
                for bar in (.8,.9,1.):
                    for field in FIELDS:
                        path = args.root/"pads"/source/f"{gas}-{bar:g}bar-{field}Vcm.npz"
                        counts, leak = load_counts(path, layout)
                        rows.append([gas, round(bar*1000), source, field, *leak])
                        fig = make_page(gas, bar, field, source, counts, layout, leak, limits[gas])
                        pdf.savefig(fig)
                        plt.close(fig)
    pd.DataFrame(rows, columns=["gas","pressure_mbar","source","field_V_cm","p16_pct","median_pct",
                                 "p84_pct"]).to_csv(args.output/"other-bonded-leakage.csv",index=False)


if __name__ == "__main__":
    main()
