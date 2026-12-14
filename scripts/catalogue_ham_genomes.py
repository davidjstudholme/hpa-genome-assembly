#!/usr/bin/env python3
"""Read NCBI package metadata, calculate FASTA statistics, exclude target oomycete."""
import csv
import json
import sys
from pathlib import Path

def fasta_stats(path):
    counts = dict.fromkeys("ACGT", 0)
    total = records = 0
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                records += 1
            else:
                seq = line.strip().upper()
                total += len(seq)
                for base in counts:
                    counts[base] += seq.count(base)
    canonical = sum(counts.values())
    if not records or not canonical:
        raise ValueError(f"Empty FASTA: {path}")
    return total, records, 100*(counts["G"]+counts["C"])/canonical, total-canonical

def main():
    work = Path(sys.argv[1])
    query, reference = [], []
    fields = ["project","accession","organism","taxid","biosample","assembly_level","bp","records","gc_pct_acgt","non_acgt_bp","role","fasta"]
    with (work/"catalogue.tsv").open("w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        for project in ("PRJNA297499","PRJNA298674","PRJNA1011284"):
            data = work/project/"ncbi_dataset/data"
            metadata = data/"assembly_data_report.jsonl"
            seen = set()
            for line in metadata.read_text().splitlines():
                row = json.loads(line)
                acc = row["accession"]
                if acc in seen:
                    raise ValueError(f"Duplicate accession {acc}")
                seen.add(acc)
                org = row.get("organism", {})
                name = org.get("organismName", "")
                if not name:
                    raise ValueError(f"Missing organism name: {acc}")
                info = row.get("assemblyInfo", {})
                paths = sorted((data/acc).glob("*_genomic.fna"))
                if len(paths) != 1:
                    raise ValueError(f"Expected one genomic FASTA for {acc}: {paths}")
                path = paths[0].resolve()
                bp, n, gc, ambiguous = fasta_stats(path)
                if name.lower().startswith("hyaloperonospora") or acc.split(".")[0] in {"GCA_001414265","GCA_001414525"}:
                    role = "excluded_oomycete"
                elif acc.startswith("GCF_"):
                    role = "excluded_refseq_copy"
                elif project == "PRJNA1011284":
                    role = "reference_candidate"
                    reference.append(str(path))
                else:
                    role = "query_candidate"
                    query.append(str(path))
                writer.writerow([project, acc, name, org.get("taxId",""), info.get("biosample",{}).get("accession",""), info.get("assemblyLevel",""), bp,n,f"{gc:.3f}",ambiguous,role,path])
    if not query or not reference:
        raise ValueError("Empty comparison set")
    for label, paths in (("query",query),("reference",reference)):
        (work/f"{label}.list").write_text("\n".join(paths)+"\n")
    print(f"{len(query)} query candidates; {len(reference)} reference candidates. Review catalogue taxonomy before interpreting comparisons.")

if __name__ == "__main__":
    main()
