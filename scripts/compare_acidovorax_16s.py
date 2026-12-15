#!/usr/bin/env python3
"""Predict and compare all 16S copies in Hpa-609 and its seven HAM comparators.

Run from repository root with Python, barrnap (0.9) and BLAST+ on PATH.
Uses only the existing downloaded GenBank FASTAs. BLAST results are local
alignments, not global identities or proof of exact ASV membership.
"""
import argparse
import csv
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
QUERY = "GCA_056989755.1"
FIELDS = ("qseqid sseqid pident length mismatch gapopen qstart qend "
          "sstart send qlen slen evalue bitscore").split()


def read_fasta(path):
    seqs = {}
    key = None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            key = line[1:].split()[0]
            if key in seqs:
                raise ValueError(f"Duplicate FASTA ID {key} in {path}")
            seqs[key] = []
        elif line.strip():
            if key is None:
                raise ValueError(f"Sequence before FASTA header in {path}")
            seqs[key].append(line.strip().upper())
    return {k: "".join(v) for k, v in seqs.items()}


def write_fasta(path, records):
    with path.open("w") as handle:
        for key, seq in records:
            handle.write(f">{key}\n")
            for i in range(0, len(seq), 80):
                handle.write(seq[i:i+80] + "\n")


def extract(acc, path, gff):
    seqs = read_fasta(path)
    for line in gff.read_text().splitlines():
        if line == "##FASTA":
            break
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) != 9:
            raise ValueError(f"Unexpected GFF3 line: {line}")
        contig, _, feature, start, end, _, strand, _, attrs = fields
        if feature != "rRNA" or not (
            "Name=16S_rRNA" in attrs or "product=16S ribosomal RNA" in attrs
        ):
            continue
        start, end = int(start), int(end)
        if not 1 <= start <= end <= len(seqs[contig]) or strand not in ("+", "-"):
            raise ValueError(f"Invalid coordinates/strand: {line}")
        seq = seqs[contig][start-1:end]
        if strand == "-":
            seq = seq.translate(str.maketrans("ACGTRYMKBDHVSWN", "TGCAYRKMVHDBSWN"))[::-1]
        ident = f"{acc}|{contig}|{start}-{end}|{strand}"
        yield ident, seq, (acc, ident, len(seq), contig, start, end, strand, attrs)


def compare(query, subject, output, task="blastn"):
    raw = output.with_suffix(".raw.tsv")
    subprocess.run(["blastn", "-task", task, "-query", str(query),
                    "-subject", str(subject), "-dust", "no",
                    "-max_target_seqs", "10000", "-max_hsps", "1",
                    "-outfmt", "6 " + " ".join(FIELDS), "-out", str(raw)],
                   check=True)
    with output.open("w") as out, raw.open() as inp:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS + ["query_coverage_pct", "subject_coverage_pct"])
        for line in inp:
            row = line.rstrip("\n").split("\t")
            qcov = 100*(abs(int(row[7])-int(row[6]))+1)/int(row[10])
            scov = 100*(abs(int(row[9])-int(row[8]))+1)/int(row[11])
            writer.writerow(row + [f"{qcov:.2f}", f"{scov:.2f}"])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workdir", type=Path, default=ROOT/"ham_workdir")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--asv", type=Path, help="Optional independently verified published ASV FASTA")
    args = p.parse_args()
    work = args.workdir.resolve()
    out = work/"acidovorax_16s"
    out.mkdir(parents=True, exist_ok=True)
    with (ROOT/"docs/ham_acidovorax_ani_sensitive.tsv").open() as handle:
        refs = [r["reference_accession"] for r in csv.DictReader(handle, delimiter="\t")]
    with (work/"catalogue.tsv").open() as handle:
        paths = {r["accession"]: Path(r["fasta"]) for r in csv.DictReader(handle, delimiter="\t")
                 if r["accession"] in [QUERY, *refs]}
    if set(paths) != {QUERY, *refs} or len(refs) != 7:
        raise ValueError("Expected Hpa-609 and the seven comparison genomes")
    with (out/"versions.txt").open("w") as log:
        for command in (["barrnap", "--version"], ["blastn", "-version"]):
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    qrecords, rrecords = [], []
    with (out/"16s_copies.tsv").open("w") as counts, (out/"16s_inventory.tsv").open("w") as inv:
        countwriter = csv.writer(counts, delimiter="\t", lineterminator="\n")
        writer = csv.writer(inv, delimiter="\t", lineterminator="\n")
        countwriter.writerow(["accession", "predicted_16S_copies"])
        writer.writerow(["accession", "sequence_id", "length_bp", "contig",
                         "start", "end", "strand", "gff_attributes"])
        for acc in [QUERY, *refs]:
            gff = out/f"{acc}.gff"
            with gff.open("w") as handle, (out/f"{acc}.barrnap.log").open("w") as log:
                subprocess.run(["barrnap", "--kingdom", "bac", "--threads",
                                str(args.threads), str(paths[acc])],
                               stdout=handle, stderr=log, check=True)
            hits = list(extract(acc, paths[acc], gff))
            countwriter.writerow([acc, len(hits)])
            if not hits:
                print(f"WARNING: no predicted 16S in {acc}; inspect GFF/log and assembly.")
            for ident, seq, row in hits:
                writer.writerow(row)
                (qrecords if acc == QUERY else rrecords).append((ident, seq))
    qfa, rfa = out/"hpa609_16s.fna", out/"reference_16s.fna"
    write_fasta(qfa, qrecords)
    write_fasta(rfa, rrecords)
    if not qrecords or not rrecords:
        raise ValueError("No 16S sequences for at least one comparison group")
    compare(qfa, rfa, out/"hpa609_vs_refs.tsv")
    if args.asv:
        allfa = out/"all_16s.fna"
        write_fasta(allfa, qrecords + rrecords)
        compare(args.asv.resolve(), allfa, out/"asv_vs_16s.tsv")
    print(f"Results: {out}")


if __name__ == "__main__":
    main()
