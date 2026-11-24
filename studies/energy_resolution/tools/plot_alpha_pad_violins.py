"""Compare 98-pad charge distributions using the paired incident-alpha samples."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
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
        return counts[:, labels.get_indexer(layout.index)]


def draw_panel(ax, occupancy, counts, layout, source_title, summaries):
    # Equal log-charge bins, normalized to each pad's largest positive bin.
    # The lower axis shows occupancy so zeros remain explicit.
    edges = np.arange(-0.06, 5.75, 0.12)
    for i, (label, pad) in enumerate(layout.iterrows()):
        values = counts[:, i]
        hits = values[values > 0]
        color = COLORS[int(pad.group)]
        fractions = len(hits) / len(values)
        occupancy.bar(i, fractions, width=0.76, color=color)
        q16, median, q84 = np.percentile(values, [16, 50, 84])
        summaries.append(dict(channel=label, group=GROUPS[int(pad.group)], events=len(values),
                              hit_fraction=fractions, mean_e=values.mean(), q16_e=q16,
                              median_e=median, q84_e=q84, max_e=values.max(),
                              median_positive_e=np.median(hits) if len(hits) else np.nan))
        if not len(hits):
            continue
        density, _ = np.histogram(np.log10(hits), bins=edges)
        assert density.sum() == len(hits)
        width = 0.44 * density / density.max()
        ax.stairs(i + width, edges, baseline=i - width, orientation="horizontal",
                  fill=True, color=color, alpha=0.83, linewidth=0)
        ax.plot(i, np.log10(np.median(hits)), ".", color="#252a30", ms=2)
    ax.set_title(source_title, fontsize=10, loc="left", pad=2)
    ax.set_xlim(-0.7, len(layout) - 0.3)
    ax.set_ylim(-0.16, 5.56)
    ax.set_yticks(range(6), ["1", "10", "100", "1k", "10k", "100k"])
    ax.set_ylabel("Pad charge (e⁻)")
    ax.tick_params(axis="x", labelbottom=False)
    ax.grid(axis="y", lw=0.45, alpha=0.25)
    occupancy.set_ylim(0, 1.03)
    occupancy.set_yticks([0, 1], ["0", "100"])
    occupancy.set_ylabel("Hit %", fontsize=8)
    occupancy.set_xticks(range(len(layout)), [v.replace("ADC","").replace("-IN","/") for v in layout.index],
                         rotation=90, fontsize=7)
    for axis in [ax, occupancy]:
        axis.spines[["top", "right"]].set_visible(False)


def make_page(gas, bar, field, arrays, layout):
    fig = plt.figure(figsize=(17.2, 9.2))
    grid = fig.add_gridspec(5, 2, height_ratios=[3.1,.53,.52,3.1,.53],
                            left=.055,right=.99,top=.865,bottom=.09,hspace=.13,wspace=.09)
    rows = []
    for col, (key, desc) in enumerate(SOURCES.items()):
        for start, position in [(0, 0), (49, 3)]:
            ax = fig.add_subplot(grid[position, col])
            occ = fig.add_subplot(grid[position+1, col], sharex=ax)
            summaries = []
            draw_panel(ax, occ, arrays[key][:,start:start+49], layout.iloc[start:start+49], desc, summaries)
            for item in summaries:
                rows.append(dict(gas=gas, pressure_mbar=round(1000*bar), source=key, field_V_cm=field, **item))
    fig.suptitle(f"{gas}/CO₂ (90:10)     {bar*1000:.0f} mbar     {field} V/cm", x=.055, y=.98, ha="left", fontsize=19)
    handles = [Patch(color=c,label=g) for c,g in zip(COLORS,GROUPS)]
    handles.append(Line2D([],[],marker=".",ls="",color="#252a30",label="Median when hit"))
    fig.legend(handles=handles, loc="upper right",bbox_to_anchor=(.995,.99),frameon=False,ncol=4)
    fig.text(.055,.918,"Violin width shows the distribution among positive charges per log bin. Bars give the fraction of all 10,000 events with charge on each pad.",fontsize=11)
    fig.text(.055,.019,"Pad labels use ADC/input. Charge is integrated before electronics noise and saturation.",fontsize=10)
    return fig, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Parent of pads/assembly and pads/exit_5486")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    layout = ordered_layout()
    rows = []
    with PdfPages(args.output/"alpha-pad-violins.pdf") as pdf:
        for gas in ("Ne", "Ar"):
            for bar in (.8, .9, 1.):
                for field in FIELDS:
                    filename = f"{gas}-{bar:g}bar-{field:g}Vcm.npz"
                    arrays = {k:load_counts(args.root/"pads"/k/filename, layout) for k in SOURCES}
                    fig, summaries = make_page(gas, bar, field, arrays, layout)
                    rows.extend(summaries)
                    pdf.savefig(fig)
                    if (gas, bar, field) == ("Ne", 1., 100):
                        fig.savefig(args.output/"Ne-1000mbar-100Vcm-pads.png",dpi=150)
                    plt.close(fig)
    pd.DataFrame(rows).to_csv(args.output/"alpha-pad-statistics.csv",index=False)


if __name__ == "__main__":
    main()
