#!/usr/bin/env python3
"""Plot per-run competitive MAG recruitment breadth and mean depth."""
import argparse
import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import SymLogNorm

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
MAGS = [("Hpa-346","Xanthomonas"),("Hpa-609","Acidovorax"),
        ("Hpa-799","Sphingobium"),("Hpa-523","Methylophilus"),
        ("Hpa-508","Methylophilus"),("Hpa-387","Pseudomonas")]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,default=ROOT/"docs/ham_mapping_four_run_mag_metrics.tsv")
    p.add_argument("--output",type=Path,default=ROOT/"figures/ham_mapping_breadth_depth")
    args=p.parse_args()
    with args.input.open() as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    data={(r["mag"],r["run"]):r for r in rows}
    assert len(data)==len(rows), "Duplicate MAG/run pair"
    assert len({r["reference_sha256"] for r in rows})==1, "Mixed references"
    runs=[r for r in RUNS if r[0] in {x["run"] for x in rows}]
    assert set(data)=={(m,r[0]) for m,_ in MAGS for r in runs}, "Incomplete or unknown runs/MAGs"
    labels=[f"{m}  {taxon}" for m,taxon in MAGS]
    columns=[f"{iso}\n{platform}\n{run}" for run,iso,platform in runs]
    fig,axs=plt.subplots(1,2,figsize=(3.0+1.65*len(runs),4.8),sharey=True)
    fig.subplots_adjust(left=.24,right=.97,top=.76,bottom=.18,wspace=.18)
    for ax,key,title,cmap,norm,fmt in [
        (axs[0],"breadth_1x_pct","A   Genome covered at ≥1× (%)","Blues",None,".1f"),
        (axs[1],"mean_depth","B   Mean sequencing depth (×)","YlOrBr",SymLogNorm(linthresh=.01,vmin=0,vmax=1000),".3g")]:
        values=np.array([[float(data[m,r[0]][key]) for r in runs] for m,_ in MAGS])
        im=ax.imshow(values,aspect="auto",cmap=cmap,norm=norm,**({"vmin":0,"vmax":100} if norm is None else {}))
        ax.set_xticks(range(len(runs)),columns,fontsize=8)
        ax.xaxis.tick_top()
        ax.set_title(title,fontsize=11,fontweight="bold",pad=57)
        ax.tick_params(length=0)
        for i in range(len(MAGS)):
            for j in range(len(runs)):
                v=values[i,j]
                ax.text(j,i,format(v,fmt),ha="center",va="center",fontsize=9,
                        color="white" if im.norm(v)>.72 else "#222222")
        for spine in ax.spines.values(): spine.set_visible(False)
        cb=fig.colorbar(im,ax=ax,orientation="horizontal",pad=.045,fraction=.05)
        cb.ax.tick_params(labelsize=8)
    axs[0].set_yticks(range(len(MAGS)),labels,fontsize=9)
    axs[1].tick_params(labelleft=False)
    fig.text(.015,.035,"Competitive mapping; MAPQ ≥20, aligned query fraction ≥80%; identity ≥95% (Illumina), ≥85% (ONT).\nDepth colour scale is symmetric logarithmic; numeric labels are untransformed. No missing runs plotted.",fontsize=8)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    for ext in (".png",".svg"):
        fig.savefig(args.output.with_suffix(ext),dpi=300)

if __name__=="__main__":
    main()
