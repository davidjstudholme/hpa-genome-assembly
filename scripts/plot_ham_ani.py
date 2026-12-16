#!/usr/bin/env python3
"""Plot non-redundant skani results, marking sensitive-mode Acidovorax comparisons."""
import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np

root = Path(__file__).resolve().parents[1]
def read(name):
    with (root / "docs" / name).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))

groups = [
    ("Hpa-346", "Xanthomonas", "standard", []),
    ("Hpa-799", "Sphingobium", "standard", []),
    ("Hpa-523", "Methylophilus", "standard", []),
    ("Hpa-609", "Acidovorax", "sensitive", []),
]
for r in read("ham_ani_genbank.tsv"):
    q = r["query_accession"]
    if q == "GCA_056989815.1":
        continue
    group = groups[0] if q == "GCA_056989695.1" else groups[1]
    group[3].append((r["reference_accession"], float(r["ANI_pct"]),
                     float(r["AF_ref_pct"]), float(r["AF_query_pct"])))
for r in read("ham_within_project_ani.tsv"):
    if r["genome_1"] == "GCA_052173275.1":
        groups[2][3].append(("Hpa-508 (Noks1)", float(r["ANI_pct"]),
                             float(r["AF_genome_2_pct"]), float(r["AF_genome_1_pct"])))
for r in read("ham_acidovorax_ani_sensitive.tsv"):
    groups[3][3].append((r["reference_accession"], float(r["ANI_pct"]),
                        float(r["AF_ref_pct"]), float(r["AF_query_pct"])))
assert [len(g[3]) for g in groups] == [13, 1, 1, 7]

labels, values, headings = [], [], []
for mag, taxon, mode, rows in groups:
    headings.append((len(labels), f"{mag}  |  {taxon}" + ("  (sensitive mode)" if mode == "sensitive" else "")))
    labels.append("")
    values.append([np.nan] * 3)
    for label, *v in sorted(rows):
        labels.append(label)
        values.append(v)

data = np.array(values)
fig, axs = plt.subplots(1, 2, figsize=(7.1, 7.0), sharey=True,
                        gridspec_kw={"width_ratios": [1, 2]})
fig.subplots_adjust(left=.39, right=.97, top=.91, bottom=.12, wspace=.12)
for ax, v, lim, cmap, cols in zip(
        axs, [data[:, :1], data[:, 1:]], [(75,100), (0,100)],
        ["Blues","Greens"], [["Average nucleotide\nidentity (%)"],["Comparator genome\naligned (%)","Our MAG\naligned (%)"]]):
    im = ax.imshow(v, aspect="auto", cmap=cmap, norm=Normalize(*lim))
    ax.set_xticks(range(len(cols)), cols, fontsize=9)
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    for i in range(len(labels)):
        for j in range(v.shape[1]):
            if np.isfinite(v[i,j]):
                ax.text(j,i,f"{v[i,j]:.2f}",ha="center",va="center",fontsize=9,
                        color="white" if im.norm(v[i,j])>.62 else "#122431")
    for spine in ax.spines.values():
        spine.set_visible(False)
    cb=fig.colorbar(im,ax=ax,orientation="horizontal",fraction=.032,pad=.035)
    cb.set_label("%",fontsize=9)
    cb.ax.tick_params(labelsize=8)
axs[0].set_yticks(range(len(labels)),labels,fontsize=9)
axs[1].tick_params(labelleft=False)
for y, heading in headings:
    axs[0].text(-1.18,y,heading,transform=axs[0].get_yaxis_transform(),
                ha="left",va="center",fontsize=9.2,fontweight="bold",clip_on=False)
fig.text(.02,.015,"Standard and sensitive-mode results are distinguished above. Unreported pairs are omitted.\nHpa-800 is excluded because it duplicates Hpa-799 chromosome 2.",fontsize=8)
out=root/"figures"
out.mkdir(exist_ok=True)
fig.savefig(out/"ham_ani.png",dpi=300)
fig.savefig(out/"ham_ani.svg")
