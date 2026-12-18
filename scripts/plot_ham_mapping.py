#!/usr/bin/env python3
"""Plot competitive MAG recruitment breadth and mean depth from archived TSVs."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, Normalize
from matplotlib.ticker import FuncFormatter
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RUNS = [
    ("SRR3254743", "Cala2", "HiSeq 2000"),
    ("SRR34103947", "Cala2", "PromethION"),
    ("SRR33638434", "Cala2", "NovaSeq X"),
    ("SRR3254744", "Noks1", "HiSeq 2000"),
    ("SRR34108134", "Noks1", "PromethION"),
    ("SRR33638550", "Noks1", "NovaSeq X"),
    ("SRR33638551", "Noks1", "NovaSeq X"),
]
MAGS = [
    ("Hpa-346", "Xanthomonas"), ("Hpa-609", "Acidovorax"),
    ("Hpa-799", "Sphingobium"), ("Hpa-523", "Methylophilus"),
    ("Hpa-508", "Methylophilus"), ("Hpa-387", "Pseudomonas"),
]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, default=ROOT/"docs/ham_mapping_seven_run_mag_metrics.tsv")
    p.add_argument("--output", type=Path, default=ROOT/"figures/ham_mapping_seven_runs")
    args = p.parse_args()
    with args.input.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    data = {(r["mag"], r["run"]): r for r in rows}
    runs = [r for r in RUNS if r[0] in {x["run"] for x in rows}]
    if not runs or len(data) != len(rows) or set(data) != {(m, r[0]) for m, _ in MAGS for r in runs}:
        raise ValueError("Unknown, incomplete or duplicate MAG/run pairs")
    if len({r["reference_sha256"] for r in rows}) != 1:
        raise ValueError("Mixed reference checksums")

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                         "svg.fonttype": "none", "svg.hashsalt": "ham-mapping"})
    fig, axs = plt.subplots(2, 1, figsize=(9.1, 7.1))
    fig.subplots_adjust(left=.23, right=.86, top=.87, bottom=.07, hspace=.54)
    for i, (ax, key, title, cmap, norm, fmt) in enumerate(zip(
        axs, ["breadth_1x_pct", "mean_depth"],
        ["A    Genome covered at ≥1× (%)", "B    Mean sequencing depth (×)"],
        ["Blues", "YlOrBr"], [Normalize(0, 100), LogNorm(.001, 1000)], [".1f", ".3g"]
    )):
        v = np.array([[float(data[m, r[0]][key]) for r in runs] for m, _ in MAGS])
        if not np.isfinite(v).all() or (v < 0).any() or (i == 0 and (v > 100).any()):
            raise ValueError("Invalid coverage or depth")
        colors = plt.get_cmap(cmap).copy()
        colors.set_bad("#ffffff")
        colors.set_under(colors(0))
        im = ax.imshow(np.ma.masked_equal(v, 0) if i else v, cmap=colors, norm=norm, aspect="auto")
        ax.set_title(title, loc="left", fontweight="bold", pad=45, fontsize=11)
        ax.set_xticks(range(len(runs)), [f"{p}\n{r}" for r, _, p in runs], fontsize=7)
        ax.xaxis.tick_top()
        ax.set_yticks(range(len(MAGS)), [f"{m}  " + r"$\it{" + g + "}$" for m, g in MAGS], fontsize=8)
        ax.tick_params(length=0, pad=3)
        for isolate in ("Cala2", "Noks1"):
            indices = [j for j, r in enumerate(runs) if r[1] == isolate]
            if indices:
                ax.text(np.mean(indices), 1.19, isolate, transform=ax.get_xaxis_transform(),
                        ha="center", va="bottom", fontweight="bold", fontsize=10)
        for j in range(1, len(runs)):
            boundary = runs[j][1] != runs[j-1][1]
            ax.axvline(j-.5, c="#444444" if boundary else "white", lw=1.7 if boundary else .7)
        for y in np.arange(.5, len(MAGS)-.5, 1):
            ax.axhline(y, c="white", lw=.7)
        for a in range(len(MAGS)):
            for b in range(len(runs)):
                val = v[a, b]
                rgb = (1, 1, 1) if i and val == 0 else im.cmap(im.norm(val))[:3]
                lum = .2126*rgb[0] + .7152*rgb[1] + .0722*rgb[2]
                ax.text(b, a, format(val, fmt), ha="center", va="center", fontsize=8.5,
                        color="white" if lum < .46 else "#161616")
        for spine in ax.spines.values():
            spine.set_visible(False)
        cb = fig.colorbar(im, ax=ax, fraction=.045, pad=.025)
        if i:
            cb.set_ticks([.001, .01, .1, 1, 10, 100, 1000])
            cb.ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        cb.ax.tick_params(labelsize=8, length=2)
        cb.outline.set_visible(False)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output.with_suffix(".png"), dpi=350, facecolor="white")
    fig.savefig(args.output.with_suffix(".svg"), dpi=350, facecolor="white", metadata={"Date": None})


if __name__ == "__main__":
    main()
