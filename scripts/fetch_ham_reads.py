#!/usr/bin/env python3
"""Retrieve and verify ENA raw FASTQs for the seven registered Hpa runs.

By default only retrieves metadata and reports available files/sizes.
--download SRR... retrieves chosen run(s); --all retrieves all.
No unverified download is marked ready. Uses curl (HTTPS by default; HTTP/FTP explicitly selectable), not SRA Toolkit.
"""
import argparse
import csv
import hashlib
import re
import shutil
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIELDS = ["run_accession", "study_accession", "secondary_study_accession", "sample_accession",
          "secondary_sample_accession", "library_layout", "instrument_platform",
          "instrument_model", "read_count", "base_count", "fastq_ftp", "fastq_md5",
          "fastq_bytes"]
MANIFEST = ["run", "isolate", "technology", "read1", "read2", "status"]
FILES = ["run", "mate", "url", "md5", "bytes", "local_file"]


def tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, fields, rows):
    tmp = path.with_suffix(path.suffix+".tmp")
    with tmp.open("w") as f:
        w = csv.DictWriter(f, delimiter="\t", fieldnames=fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def report(run, path):
    tmp = path.with_suffix(".tmp")
    subprocess.run(["curl", "-fsSL", "--retry", "3", "--connect-timeout", "30",
                    "--get", "https://www.ebi.ac.uk/ena/portal/api/filereport",
                    "--data-urlencode", "accession="+run,
                    "--data-urlencode", "result=read_run",
                    "--data-urlencode", "fields="+",".join(FIELDS),
                    "--data-urlencode", "format=tsv", "-o", str(tmp)], check=True)
    rows = tsv(tmp)
    if len(rows) != 1 or rows[0].get("run_accession") != run:
        raise ValueError(f"{run}: ENA did not return exactly one matching run")
    tmp.replace(path)
    return rows[0]


def plan(row, record, reads, transport='https'):
    run = row["run"]
    paired = row["technology"] == "Illumina"
    if record["library_layout"] != ("PAIRED" if paired else "SINGLE"):
        raise ValueError(f"{run}: unexpectedly reported library layout {record['library_layout']}")
    if record["instrument_platform"] not in ({"ILLUMINA"} if paired else {"OXFORD_NANOPORE"}):
        raise ValueError(f"{run}: unexpectedly reported platform {record['instrument_platform']}")
    # ENA study_accession is typically PRJNA; secondary_study_accession is SRP.
    # Validate both accession namespaces against the expected project/study pair.
    study_alias = {"PRJNA297499": "SRP072057", "PRJNA298674": "SRP072058"}
    expected_project = row["bioproject"]
    expected = {expected_project, study_alias[expected_project]}
    observed = {record.get(k, "") for k in ("study_accession", "secondary_study_accession")} - {""}
    if expected_project not in observed or not observed <= expected:
        raise ValueError(f"{run}: unexpected ENA project/study identifiers {sorted(observed)}; expected {sorted(expected)}")
    urls, hashes, sizes = (record[k].split(";") if record[k] else []
                           for k in ("fastq_ftp", "fastq_md5", "fastq_bytes"))
    if not urls:
        raise ValueError(f"{run}: no ENA-generated FASTQ links; consider SRA Toolkit")
    if len(urls) != len(hashes) or len(urls) != len(sizes) or len(urls) != (2 if paired else 1):
        raise ValueError(f"{run}: unexpected file count/layout; inspect metadata, do not drop reads")
    out = []
    for url, md5, size in zip(urls, hashes, sizes):
        if not url.startswith("ftp.sra.ebi.ac.uk/"):
            raise ValueError(f"{run}: unexpected FASTQ host")
        if not re.fullmatch(r"[0-9a-fA-F]{32}", md5) or int(size) <= 0:
            raise ValueError(f"{run}: invalid metadata checksum or size")
        name = url.rsplit("/", 1)[-1]
        if paired:
            match = re.fullmatch(re.escape(run)+r"_([12])\.fastq\.gz", name)
            if not match:
                raise ValueError(f"{run}: cannot identify mate from {name}")
            mate = match.group(1)
            local = reads/f"{run}_{mate}.fastq.gz"
        else:
            if not name.endswith(".fastq.gz"):
                raise ValueError(f"{run}: unexpected file name {name}")
            mate = "single"
            local = reads/f"{run}.fastq.gz"
        out.append(dict(run=run, mate=mate, url=transport+"://"+url, md5=md5.lower(),
                        bytes=int(size), local_file=str(local)))
    if paired and {f["mate"] for f in out} != {"1", "2"}:
        raise ValueError(f"{run}: duplicate or missing mate")
    return sorted(out, key=lambda x: x["mate"])


def verified(path, item):
    if not path.is_file() or path.stat().st_size != item["bytes"]:
        return False
    with path.open("rb") as f:
        return hashlib.file_digest(f, "md5").hexdigest() == item["md5"]


def download(item):
    path = Path(item["local_file"])
    if path.exists():
        if not verified(path, item):
            raise ValueError(f"Existing {path} does not match ENA size/MD5; not overwriting")
        print(f"Verified existing {path.name}")
        return
    part = path.with_suffix(path.suffix+".part")
    remaining = item["bytes"] - (part.stat().st_size if part.exists() else 0)
    if remaining < 0:
        raise ValueError(f"Partial download exceeds expected size: {part}")
    if remaining > shutil.disk_usage(path.parent).free:
        raise OSError(f"Insufficient free space for {path.name}")
    # Restart curl on each interruption so -C - recalculates the offset from
    # the actual partial file. curl's built-in retry is insufficient for
    # partial-file errors (exit 18), particularly across FTP connections.
    transient = {5, 6, 7, 18, 28, 52, 55, 56, 92}
    no_progress = 0
    for attempt in range(1, 21):
        before = part.stat().st_size if part.exists() else 0
        if before > item["bytes"]:
            raise ValueError(f"Partial download exceeds expected size: {part}")
        if before == item["bytes"]:
            break
        if item["bytes"] - before > shutil.disk_usage(path.parent).free:
            raise OSError(f"Insufficient free space for {path.name}")
        result = subprocess.run(["curl", "-fL", "--connect-timeout", "30",
                                 "--speed-time", "120", "--speed-limit", "1024",
                                 "-C", "-", "-o", str(part), item["url"]])
        after = part.stat().st_size if part.exists() else 0
        if after > item["bytes"] or after < before:
            raise ValueError(f"Unexpected partial file size after transfer: {part}")
        if after == item["bytes"]:
            break
        if result.returncode and result.returncode not in transient:
            raise subprocess.CalledProcessError(result.returncode, result.args)
        no_progress = no_progress + 1 if after == before else 0
        if no_progress >= 3:
            raise OSError(f"No new bytes in three consecutive attempts: {part} "
                          f"({after}/{item['bytes']} bytes). Try another transport later.")
        if attempt == 20:
            raise OSError(f"Download still incomplete after 20 attempts: {part} "
                          f"({after}/{item['bytes']} bytes). Rerun to resume.")
        print(f"{path.name}: transfer interrupted (curl {result.returncode}); "
              f"retained {after}/{item['bytes']} bytes; resuming ({attempt+1}/20)",
              flush=True)
        time.sleep(min(30, 2*attempt))
    if not verified(part, item):
        raise ValueError(f"Download size/MD5 mismatch; not promoting {part}")
    part.replace(path)
    print(f"Verified {path.name}: {item['md5']}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--download", action="append", default=[], metavar="SRR")
    p.add_argument("--all", action="store_true")
    p.add_argument("--transport", choices=["https", "http", "ftp"], default="https",
                   help="ENA public FASTQ transport; metadata requests remain HTTPS")
    args = p.parse_args()
    work = ROOT/"ham_workdir"
    reads = work/"reads"
    metadata = work/"ena_metadata"
    mapping = work/"mapping"
    for directory in (reads, metadata, mapping):
        directory.mkdir(parents=True, exist_ok=True)
    runs = tsv(ROOT/"docs/runs.tsv")
    chosen = {r["run"] for r in runs} if args.all else set(args.download)
    if not chosen <= {r["run"] for r in runs}:
        p.error("Unknown SRR accession")
    reports, allfiles, manifest, errors = [], [], [], []
    for row in runs:
        run = row["run"]
        result = dict(run=run, isolate=row["isolate"], technology=row["technology"],
                      read1="", read2="", status="not downloaded")
        try:
            record = report(run, metadata/f"{run}.tsv")
            reports.append(record)
            files = plan(row, record, reads, args.transport)
            allfiles.extend(files)
            print(f"{run}\t{record['instrument_model']}\t{sum(f['bytes'] for f in files)/1e9:.3f} GB",
                  flush=True)
            if run in chosen:
                for item in files:
                    download(item)
                # Download already checked all files; avoid hashing a second time.
                ready = True
            else:
                ready = all(verified(Path(item["local_file"]), item) for item in files)
            if ready:
                result.update(status="ready", read1=files[0]["local_file"],
                              read2=files[1]["local_file"] if len(files)==2 else "")
        except (ValueError, OSError, subprocess.CalledProcessError) as exc:
            result["status"] = "blocked: "+str(exc).replace("\t", " ").replace("\n", " ")
            print(f"{run}: {result['status']}", flush=True)
            if run in chosen:
                errors.append(run)
        manifest.append(result)
    write(metadata/"ena_runs.tsv", FIELDS, reports)
    write(metadata/"ena_files.tsv", FILES, allfiles)
    write(mapping/"ena_read_manifest.tsv", MANIFEST, manifest)
    print(f"Total available compressed FASTQ size: {sum(f['bytes'] for f in allfiles)/1e9:.3f} GB")
    print(f"Mapping manifest: {mapping/'ena_read_manifest.tsv'}")
    if errors:
        raise SystemExit("One or more requested downloads blocked: "+", ".join(errors))


if __name__ == "__main__":
    main()
