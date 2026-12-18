#!/usr/bin/env python3
"""Plot competitive MAG recruitment breadth, mean depth and depth per input Gb."""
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
    ("SRR3254744", "Noks1", "HiSeq 2000"),
    ("SRR34103947", "Cala2", "PromethION"),
    ("SRR33638434", "Cala2", "NovaSeq X"),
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
    p.add_argument("--normalised-output", type=Path, help="Optional derived TSV; never overwrites input")
    args = p.parse_args()
    with args.input.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    data = {(r["mag"], r["run"]): r for r in rows}
    runs = [r for r in RUNS if r[0] in {x["run"] for x in rows}]
    if not runs or len(data) != len(rows) or set(data) != {(m, r[0]) for m, _ in MAGS for r in runs}:
        raise ValueError("Unknown, incomplete or duplicate MAG/run pairs")
    if len({r["reference_sha256"] for r in rows}) != 1:
        raise ValueError("Mixed reference checksums")

    # Use actual sequenced bases, not read counts or compressed FASTQ bytes.
    for run, _, _ in runs:
        bases = {int(data[m, run]["total_bases"]) for m, _ in MAGS}
        if len(bases) != 1 or min(bases) <= 0:
            raise ValueError(f"Inconsistent or nonpositive FASTQ base totals: {run}")
        for m, _ in MAGS:
            r = data[m, run]
            r["mean_depth_per_input_gb"] = float(r["mean_depth"]) * 1e9 / int(r["total_bases"])
    if args.normalised_output:
        if args.normalised_output.resolve() == args.input.resolve():
            raise ValueError("Derived TSV must not overwrite input")
        args.normalised_output.parent.mkdir(parents=True, exist_ok=True)
        fields = ["run", "isolate", "technology", "accession", "mag", "genome_bp",
                  "total_bases", "mean_depth", "mean_depth_per_input_gb", "reference_sha256"]
        with args.normalised_output.open("w") as f:
            w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for row in rows:
                out = {k: row[k] for k in fields}
                out["mean_depth_per_input_gb"] = f'{row["mean_depth_per_input_gb"]:.9g}'
                w.writerow(out)

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                         "svg.fonttype": "none", "svg.hashsalt": "ham-mapping"})
    # These cohorts follow the independent sampling/preparation history,
    # not inferred dates from SRA release or instrument metadata.
    historical = {"SRR3254743", "SRR3254744"}
    groups = [
        ("Historical samples", [r for r in runs if r[0] in historical]),
        ("Recent samples", [r for r in runs if r[0] not in historical]),
    ]
    groups = [(label, group) for label, group in groups if group]
    fig, axs = plt.subplots(
        3, len(groups)+1, figsize=(10.2, 10.9), squeeze=False,
        gridspec_kw={"width_ratios": [len(group) for _, group in groups]+[.24]},
    )
    fig.subplots_adjust(left=.22, right=.91, top=.865, bottom=.045, hspace=.82, wspace=.17)
    for i, (key, title, cmap, norm, fmt) in enumerate(zip(
        ["breadth_1x_pct", "mean_depth", "mean_depth_per_input_gb"],
        ["A    Genome covered at ≥1× (%)", "B    Mean sequencing depth (×)",
         "C    Mean depth per Gb of input sequence (×/Gb)"],
        ["Blues", "YlOrBr", "Purples"],
        [Normalize(0, 100), LogNorm(.001, 1000), LogNorm(.0001, 100)], [".1f", ".3g", ".3g"]
    )):
        fig.text(axs[i, 0].get_position().x0, axs[i, 0].get_position().y1+.096,
                 title, fontweight="bold", fontsize=11, va="bottom")
        for j, (label, group) in enumerate(groups):
            ax = axs[i, j]
            v = np.array([[float(data[m, r[0]][key]) for r in group] for m, _ in MAGS])
            if not np.isfinite(v).all() or (v < 0).any() or (i == 0 and (v > 100).any()):
                raise ValueError("Invalid coverage or depth")
            colors = plt.get_cmap(cmap).copy()
            colors.set_bad("#ffffff")
            colors.set_under(colors(0))
            im = ax.imshow(np.ma.masked_equal(v, 0) if i else v, cmap=colors, norm=norm, aspect="auto")
            ax.set_xticks(range(len(group)), [f"{iso}\n{platform}\n{r}" for r, iso, platform in group], fontsize=7)
            ax.xaxis.tick_top()
            ax.set_yticks(range(len(MAGS)), [f"{m}  " + r"$\it{" + g + "}$" for m, g in MAGS] if j == 0 else [""]*len(MAGS))
            ax.tick_params(length=0, pad=3, labelsize=8, axis="y")
            ax.tick_params(length=0, pad=3, axis="x")
            ax.text(.5, 1.33, label, transform=ax.transAxes, ha="center", va="bottom",
                    fontweight="bold", fontsize=10)
            for k in range(1, len(group)):
                boundary = group[k][1] != group[k-1][1]
                ax.axvline(k-.5, c="#444444" if boundary else "white", lw=1.7 if boundary else .7)
            for y in np.arange(.5, len(MAGS)-.5, 1):
                ax.axhline(y, c="white", lw=.7)
            for a in range(len(MAGS)):
                for b in range(len(group)):
                    val = v[a, b]
                    rgb = (1, 1, 1) if i and val == 0 else im.cmap(im.norm(val))[:3]
                    lum = .2126*rgb[0] + .7152*rgb[1] + .0722*rgb[2]
                    ax.text(b, a, format(val, fmt), ha="center", va="center", fontsize=8.5,
                            color="white" if lum < .46 else "#161616")
            for spine in ax.spines.values():
                spine.set_visible(False)
        cb = fig.colorbar(im, cax=axs[i, -1])
        if i:
            cb.set_ticks([.001, .01, .1, 1, 10, 100, 1000] if i == 1 else [.0001, .001, .01, .1, 1, 10, 100])
            cb.ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        cb.ax.tick_params(labelsize=8, length=2)
        cb.outline.set_visible(False)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output.with_suffix(".png"), dpi=350, facecolor="white")
    fig.savefig(args.output.with_suffix(".svg"), dpi=350, facecolor="white", metadata={"Date": None})


if __name__ == "__main__":
    main()
