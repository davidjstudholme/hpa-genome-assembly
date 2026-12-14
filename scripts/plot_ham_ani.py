#!/usr/bin/env python3
"""Publication figure: all reported nonredundant HAM comparisons plus Methylophilus."""
import csv
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
import numpy as np

root = Path(__file__).resolve().parents[1]
names = {
"031843485":"WCS2018Noco2-15","031843505":"WCS2018Noco2-14",
"036668155":"WCS2019Cala2-53","031843605":"WCS2018Cala2-20",
"031843525":"WCS2018Noco2-27","031843685":"WCS2017Cala2-12",
"031843625":"WCS2018Cala2-13","031843645":"WCS2018Cala2-21",
"031843665":"WCS2017Noco2-62","031843565":"WCS2018Cala2-7",
"031843585":"WCS2018Cala2-18","031843465":"WCS2018Noco2-28",
"031843545":"WCS2018Noco2-18","031843765":"WCS2017Hpa-17"}
with (root/"docs/ham_ani_genbank.tsv").open() as f:
    records = list(csv.DictReader(f, delimiter="\t"))
rows = []
for x in records:
    q=x["query_accession"]
    if q=="GCA_056989815.1":
        continue
    label=names[x["reference_accession"].split("_")[1].split(".")[0]]
    group="Xanthomonas" if q=="GCA_056989695.1" else "Sphingobium"
    rows.append((group,label,float(x["ANI_pct"]),float(x["AF_ref_pct"]),float(x["AF_query_pct"])))
rows.sort(key=lambda r:(r[0]!="Xanthomonas",r[1]))
with (root/"docs/ham_within_project_ani.tsv").open() as f:
    for x in csv.DictReader(f,delimiter="\t"):
        if x["genome_1"]=="GCA_052173275.1":
            rows.append(("Methylophilus","Hpa-508 (Noks1)",float(x["ANI_pct"]),float(x["AF_genome_2_pct"]),float(x["AF_genome_1_pct"])))
assert len(rows)==15
values=np.array([r[2:] for r in rows])
fig,axes=plt.subplots(1,2,figsize=(7.3,6.8),gridspec_kw={"width_ratios":[1,2]},sharey=True)
fig.subplots_adjust(left=.39,right=.96,bottom=.16,top=.87,wspace=.16)
for ax,data,lim,cmap,labels,title in zip(axes,[values[:,:1],values[:,1:]],[(95,100),(80,100)],["Blues","Greens"],[["ANI"],["Comparator AF","Focal MAG AF"]],["A  Nucleotide identity","B  Aligned fraction"]):
    im=ax.imshow(data,aspect="auto",cmap=cmap,norm=Normalize(*lim))
    ax.set_xticks(range(len(labels)),labels,fontsize=9)
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    ax.set_title(title,fontsize=10,pad=27,loc="left",fontweight="bold")
    for i in range(len(rows)):
        for j in range(data.shape[1]):
            v=data[i,j]
            ax.text(j,i,f"{v:.2f}",ha="center",va="center",fontsize=8,color="white" if im.norm(v)>.62 else "#16232b")
    for y in [12.5,13.5]:
        ax.axhline(y,color="white",lw=3)
    for s in ax.spines.values():s.set_visible(False)
    cb=fig.colorbar(im,ax=ax,orientation="horizontal",fraction=.045,pad=.055)
    cb.set_label("%",fontsize=8)
    cb.ax.tick_params(labelsize=8)
axes[0].set_yticks(range(len(rows)),[r[1] for r in rows],fontsize=8)
axes[1].tick_params(labelleft=False)
for y,label in [(6,"Hpa-346"),(13,"Hpa-799"),(14,"Hpa-523")]:
    axes[0].text(-.10,y,label,transform=axes[0].get_yaxis_transform(),ha="right",va="center",fontsize=8,fontweight="bold",clip_on=False)
# Group labels in the outer margin instead of obscuring comparator names.
for t in axes[0].texts:
    if t.get_text().startswith("Hpa-"): t.set_x(-1.30)
fig.text(.02,.025,"Reported non-redundant comparisons only; skani 0.4.0, estimated ANI.\nHpa-800 excluded as an exact duplicate of Hpa-799 chromosome 2.",fontsize=8)
out=root/"figures"
out.mkdir(exist_ok=True)
fig.savefig(out/"ham_ani.png",dpi=300,bbox_inches="tight")
fig.savefig(out/"ham_ani.svg",bbox_inches="tight")
