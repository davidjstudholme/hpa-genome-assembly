#!/usr/bin/env python3
"""Competitive, per-SRA-run read recruitment to six Hpa bacterial MAGs.

Use untrimmed public FASTQ files; see docs/ham_read_mapping_workflow.md.
No sequence data are downloaded and no BAM/SAM is retained. All intermediate
files and summaries live in the ignored ham_workdir/mapping directory.
"""
import argparse
import csv
import gzip
import hashlib
import json
import shlex
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MAG = {
    "GCA_052173275.1": ("Hpa-523", 3372929),
    "GCA_056989695.1": ("Hpa-346", 5301905),
    "GCA_056989735.1": ("Hpa-387", 6261578),
    "GCA_056989755.1": ("Hpa-609", 6074442),
    "GCA_056989775.1": ("Hpa-799", 5221616),
    "GCA_056989795.1": ("Hpa-508", 3208624),
}
DECOY = {
    "GCA_001414265.2": ("Cala2_Hpa", 72287688),
    "GCA_001414525.2": ("Noks1_Hpa", 72075420),
}
MANIFEST_FIELDS = ["run", "isolate", "technology", "read1", "read2", "status"]
PCT = lambda x, y: f"{100*x/y:.6f}" if y else "NA"


def read_tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path, fields, rows):
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def choose_read(dirs, isolate, run, suffix):
    names = [f"{run}{suffix}.{ext}" for ext in ("fastq.gz", "fq.gz", "fastq", "fq")]
    names += [f"{isolate}.{n}" for n in names]
    hits = sorted({(d / n).resolve() for d in dirs for n in names if (d / n).is_file()})
    if len(hits) > 1:
        return "", "ambiguous: " + "; ".join(map(str, hits))
    if not hits:
        return "", "missing"
    return str(hits[0]), "found"


def inventory(work, read_dirs):
    dirs = [ROOT, work.parent/"reads", *read_dirs]
    rows = []
    for r in read_tsv(ROOT/"docs/runs.tsv"):
        paired = r["technology"] == "Illumina"
        r1, s1 = choose_read(dirs, r["isolate"], r["run"], "_1" if paired else "")
        r2, s2 = choose_read(dirs, r["isolate"], r["run"], "_2") if paired else ("", "found")
        status = "ready" if s1 == s2 == "found" else f"R1 {s1}; R2 {s2}"
        rows.append(dict(run=r["run"], isolate=r["isolate"], technology=r["technology"],
                         read1=r1, read2=r2, status=status))
    path = work/"read_manifest.tsv"
    if path.exists():
        path = work/"read_manifest.discovery.tsv"
    write_tsv(path, MANIFEST_FIELDS, rows)
    print(f"Inventory: {path}")
    for r in rows:
        print(r["run"], r["technology"], r["status"], sep="\t")
    return path


def fasta_records(path):
    opener = gzip.open if path.suffix == ".gz" else open
    name = None
    parts = []
    with opener(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts).upper()
                name, parts = line[1:].strip().split()[0], []
            elif line.strip():
                if name is None:
                    raise ValueError(f"Sequence precedes header in {path}")
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts).upper()


def make_reference(work):
    # The previous HAM comparison catalogue includes both excluded oomycetes.
    catalogue = {r["accession"]: Path(r["fasta"])
                 for r in read_tsv(work.parent/"catalogue.tsv")}
    info = {}
    table = []
    ref = work/"competitive_reference.fna"
    temp = ref.with_suffix(".tmp")
    with temp.open("w") as f:
        for acc, (label, expected) in {**MAG, **DECOY}.items():
            path = catalogue.get(acc)
            if path is None or not path.is_file():
                hits = list((ROOT/"deposit_check"/"ncbi_dataset"/"data"/acc).glob("*_genomic.fna"))
                if len(hits) != 1:
                    raise FileNotFoundError(f"Missing exact accession {acc}: {path}")
                path = hits[0]
            total = 0
            for i, (original, seq) in enumerate(fasta_records(path), 1):
                name = f"{acc}|{i}|{original}"
                if name in info or not seq:
                    raise ValueError(f"Malformed reference: {name}")
                info[name] = (acc, len(seq))
                total += len(seq)
                f.write(f">{name}\n")
                for j in range(0, len(seq), 80):
                    f.write(seq[j:j+80]+"\n")
                table.append(dict(reference_id=name, accession=acc, label=label,
                                  length_bp=len(seq), sequence_sha256=hashlib.sha256(seq.encode()).hexdigest()))
            if total != expected:
                raise ValueError(f"{acc}: expected {expected} bases, found {total}")
    sha = hashlib.sha256()
    with temp.open("rb") as f:
        for block in iter(lambda: f.read(1024*1024), b""):
            sha.update(block)
    digest = sha.hexdigest()
    temp.replace(ref)
    write_tsv(work/"reference_manifest.tsv", list(table[0]), table)
    (work/"reference.sha256").write_text(digest+"\n")
    return ref, info, digest


def passes(aln, min_identity, min_fraction, min_mapq):
    if aln.mapping_quality < min_mapq or aln.mapping_quality == 255:
        return False
    if not aln.has_tag("NM") or not aln.query_length:
        return False
    # Alignment columns include substitutions, inserted and deleted bases.
    # N (skips) is not expected for genomic presets.
    columns = sum(n for op, n in aln.cigartuples if op in (0, 1, 2, 7, 8))
    return (columns > 0 and (columns-aln.get_tag("NM"))/columns >= min_identity
            and aln.query_alignment_length/aln.query_length >= min_fraction)


def run_mapping(row, ref, info, digest, work, threads, force, versions):
    import numpy as np
    import pysam

    run = row["run"]
    out = work/run
    out.mkdir(exist_ok=True)
    result = out/"mag_metrics.tsv"
    if result.exists() and not force:
        print(f"{run} already completed; use --force to rerun")
        return
    paired = row["technology"] == "Illumina"
    if row["status"] != "ready":
        raise ValueError(f"{run} is not ready: {row['status']}")
    if not row["read1"] or (paired and not row["read2"]) or (not paired and row["read2"]):
        raise ValueError(f"{run}: incorrect input layout")
    paths = [Path(row[k]).expanduser().resolve() for k in ("read1", "read2") if row[k]]
    if len(set(paths)) != len(paths) or not all(p.is_file() for p in paths):
        raise ValueError(f"{run}: missing or duplicate input files")
    # Delete only prior summary on explicitly authorised re-run; failed runs must not look complete.
    if result.exists():
        result.unlink()
    print(f"{run}: counting raw FASTQ reads and bases", flush=True)
    with (out/"input_stats.tsv").open("w") as f:
        subprocess.run(["seqkit", "stats", "-T", "-j", str(threads), *map(str, paths)],
                       stdout=f, check=True)
    stats = read_tsv(out/"input_stats.tsv")
    if len(stats) != len(paths) or any(r["format"].upper() != "FASTQ" for r in stats):
        raise ValueError(f"{run}: expected one FASTQ stats row per input")
    counts = [int(r["num_seqs"].replace(",", "")) for r in stats]
    bases = sum(int(r["sum_len"].replace(",", "")) for r in stats)
    if paired and counts[0] != counts[1]:
        raise ValueError(f"{run}: unequal paired FASTQ read counts")
    total = sum(counts)
    if not total or not bases:
        raise ValueError(f"{run}: empty FASTQ")
    min_identity = 0.95 if paired else 0.85
    min_fraction, min_mapq = 0.8, 20
    preset = "sr" if paired else "map-ont"
    cmd = ["minimap2", "-ax", preset, "-t", str(threads), str(ref), *map(str, paths)]
    print(f"{run}: FASTQ totals {total:,} reads, {bases:,} bases", flush=True)
    def input_record(p):
        print(f"{run}: calculating SHA256 of {p.name}", flush=True)
        with p.open('rb') as f:
            sha256 = hashlib.file_digest(f, 'sha256').hexdigest()
        return dict(path=str(p), bytes=p.stat().st_size, mtime_ns=p.stat().st_mtime_ns, sha256=sha256)
    provenance = dict(run=run, command=cmd, reference_sha256=digest, versions=versions, min_identity=min_identity,
                      min_aligned_query_fraction=min_fraction, min_mapq=min_mapq,
                      inputs=[input_record(p) for p in paths])
    (out/"provenance.json").write_text(json.dumps(provenance, indent=2)+"\n")
    (out/"command.txt").write_text(shlex.join(cmd)+"\n")
    raw, accepted, aligned, read_bases = Counter(), Counter(), Counter(), Counter()
    n_reads = n_bases = unmapped = 0
    # Difference arrays on MAG contigs only; add one for each aligned reference base.
    depth = {name: np.zeros(length+1, dtype=np.int32)
             for name,(acc,length) in info.items() if acc in MAG}
    print(f"{run}: starting minimap2; log: {out / 'minimap2.log'}", flush=True)
    with (out/"minimap2.log").open("w") as log:
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=log)
        try:
            with pysam.AlignmentFile(proc.stdout, "r") as sam:
                for aln in sam.fetch(until_eof=True):
                    if aln.is_secondary or aln.is_supplementary:
                        continue
                    if not aln.query_length:
                        raise ValueError(f"{run}: primary record lacks sequence: {aln.query_name}")
                    n_reads += 1
                    if n_reads % 5_000_000 == 0:
                        print(f"{run}: processed {n_reads:,}/{total:,} primary reads ({100*n_reads/total:.1f}%)", flush=True)
                    n_bases += aln.query_length
                    if aln.is_unmapped:
                        unmapped += 1
                        continue
                    name = aln.reference_name
                    acc = info[name][0]
                    raw[acc] += 1
                    if acc not in MAG or not passes(aln, min_identity, min_fraction, min_mapq):
                        continue
                    accepted[acc] += 1
                    aligned[acc] += aln.query_alignment_length
                    read_bases[acc] += aln.query_length
                    for start, end in aln.get_blocks():
                        depth[name][start] += 1
                        depth[name][end] -= 1
        except BaseException:
            proc.terminate()
            proc.wait()
            raise
        finally:
            proc.stdout.close()
        if proc.wait():
            raise RuntimeError(f"{run}: minimap2 failed; see {out/'minimap2.log'}")
    if n_reads != total or n_bases != bases or sum(raw.values())+unmapped != total:
        raise ValueError(f"{run}: FASTQ/SAM denominator mismatch: "
                         f"FASTQ {total}/{bases}; SAM {n_reads}/{n_bases}")
    print(f"{run}: mapping completed; summarising genome breadth and depth", flush=True)
    covered1, covered5, covered10, sum_depth = Counter(), Counter(), Counter(), Counter()
    for name, delta in depth.items():
        acc, length = info[name]
        d = np.cumsum(delta[:-1], dtype=np.int64)
        covered1[acc] += int(np.count_nonzero(d >= 1))
        covered5[acc] += int(np.count_nonzero(d >= 5))
        covered10[acc] += int(np.count_nonzero(d >= 10))
        sum_depth[acc] += int(d.sum())
    rows = []
    for acc, (label, length) in MAG.items():
        rows.append(dict(run=run, isolate=row["isolate"], technology=row["technology"],
                         accession=acc, mag=label, genome_bp=length, total_reads=total,
                         total_bases=bases, primary_mag_reads=raw[acc],
                         primary_mag_reads_pct=PCT(raw[acc], total),
                         accepted_reads=accepted[acc], accepted_reads_pct=PCT(accepted[acc], total),
                         accepted_read_bases=read_bases[acc],
                         aligned_query_bases=aligned[acc],
                         aligned_query_bases_pct=PCT(aligned[acc], bases),
                         breadth_1x_pct=PCT(covered1[acc], length),
                         breadth_5x_pct=PCT(covered5[acc], length),
                         breadth_10x_pct=PCT(covered10[acc], length),
                         mean_depth=f"{sum_depth[acc]/length:.6f}",
                         min_mapq=min_mapq, min_identity=min_identity, min_query_fraction=min_fraction,
                         reference_sha256=digest))
    qc = dict(run=run, total_reads=total, total_bases=bases, unmapped_reads=unmapped,
              oomycete_primary_reads=sum(raw[a] for a in DECOY),
              mag_primary_reads=sum(raw[a] for a in MAG),
              mag_accepted_reads=sum(accepted.values()))
    write_tsv(out/"run_qc.tsv", list(qc), [qc])
    write_tsv(result, list(rows[0]), rows)
    print(f"{run}: {total:,} reads, {sum(accepted.values()):,} accepted MAG reads")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workdir", type=Path, default=ROOT/"ham_workdir"/"mapping")
    p.add_argument("--reads-dir", type=Path, action="append", default=[])
    p.add_argument("--inventory", action="store_true", help="discover raw FASTQs; do not map")
    p.add_argument("--manifest", type=Path, help="default: workdir/read_manifest.tsv")
    p.add_argument("--run", action="append", help="run one or more specified SRR IDs")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--force", action="store_true")
    args = p.parse_args()
    work = args.workdir.resolve()
    work.mkdir(parents=True, exist_ok=True)
    if args.inventory:
        inventory(work, [d.resolve() for d in args.reads_dir])
        return
    if args.threads < 1:
        p.error("--threads must be positive")
    import numpy as np
    import pysam
    rows = read_tsv(args.manifest or work/"read_manifest.tsv")
    canonical = {r["run"]: r for r in read_tsv(ROOT/"docs/runs.tsv")}
    if len(rows) != len(canonical) or {r["run"] for r in rows} != set(canonical):
        raise ValueError("Manifest must contain each registered run exactly once")
    for r in rows:
        if any(r[k] != canonical[r["run"]][k] for k in ("isolate", "technology")):
            raise ValueError(f"Unexpected sample metadata: {r['run']}")
    chosen = set(args.run or canonical)
    if not chosen <= set(canonical):
        p.error("Unknown run accession")
    selected = [r for r in rows if r["run"] in chosen]
    if any(r["status"] != "ready" for r in selected):
        raise ValueError("Selected runs are not ready; review read_manifest.tsv first")
    ref, info, digest = make_reference(work)
    versions = {"minimap2": subprocess.check_output(["minimap2", "--version"], text=True).strip(),
                "seqkit": subprocess.check_output(["seqkit", "version"], text=True).strip(),
                "pysam": pysam.__version__, "numpy": np.__version__}
    (work/"versions.json").write_text(json.dumps(versions, indent=2)+"\n")
    # Avoid publishing a stale combined table if a selected run later fails.
    for name in ('mag_metrics.tsv', 'run_qc.tsv'):
        (work/name).unlink(missing_ok=True)
    for r in selected:
        run_mapping(r, ref, info, digest, work, args.threads, args.force, versions)
    complete = []
    qc = []
    for run in canonical:
        path = work/run/"mag_metrics.tsv"
        if path.exists():
            group = read_tsv(path)
            if len(group) != len(MAG) or {r["reference_sha256"] for r in group} != {digest}:
                raise ValueError(f"Stale or incomplete results for {run}; rerun with --force")
            complete.extend(group)
            qc.extend(read_tsv(work/run/"run_qc.tsv"))
    if complete:
        write_tsv(work/"mag_metrics.tsv", list(complete[0]), complete)
        write_tsv(work/"run_qc.tsv", list(qc[0]), qc)
    print(f"Completed {len(complete)//len(MAG)} of {len(canonical)} runs")


if __name__ == "__main__":
    main()
