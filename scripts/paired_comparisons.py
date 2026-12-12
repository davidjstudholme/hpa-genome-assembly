"""Report isolate-matched changes from archived summary statistics."""
import csv
from pathlib import Path
import sys

source = Path(__file__).resolve().parents[1] / "docs/assembly_metrics.tsv"
with source.open() as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))
data = {row["assembly"]: row for row in rows}
if len(data) != len(rows):
    raise ValueError("Duplicate assembly names")

writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
writer.writerow(["isolate", "baseline", "cleaned", "v1_N50_ge500_bp", "cleaned_N50_ge500_bp",
                 "N50_ratio", "change_bp_all", "v1_complete", "cleaned_complete", "markers"])
for isolate, accession in [("Cala2", "GCA_001414265.1"), ("Noks1", "GCA_001414525.1")]:
    old = data[f"{accession}_{isolate}_v1_genomic"]
    new = data[f"{isolate}.assembly.cleaned"]
    if old["markers"] != new["markers"]:
        raise ValueError("Different marker counts")
    before, after = [int(r["N50_ge500_bp"]) for r in (old, new)]
    writer.writerow([isolate, old["assembly"], new["assembly"], before, after,
                     f"{after / before:.2f}", int(new["bp_all"]) - int(old["bp_all"]),
                     old["BUSCO_complete"], new["BUSCO_complete"], new["markers"]])
