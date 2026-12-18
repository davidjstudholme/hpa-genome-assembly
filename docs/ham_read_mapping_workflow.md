# MAG read recruitment: reproducible reassessment

## Seven-run panel complete — 18 December 2026

The [completed analysis and figure](ham_mapping_results.md) supersede the intermediate four-run checkpoint below. All 42 MAG/run rows and seven QC rows are validated and archived. Use `python scripts/plot_ham_mapping.py` to regenerate the complete figure from the archived tables without downloading reads. Raw FASTQ copies have been removed after provenance archiving; re-download only if remapping is needed. The historical notes below describe earlier checkpoints, not current tasks.

## Four-run mapping panel complete — 17 December 2026

All four historical HiSeq 2000/PromethION runs completed, with 24 MAG/run rows. User-provided results archived in `docs/ham_mapping_four_run_mag_metrics.tsv` and `docs/ham_mapping_four_run_qc.tsv`. All six MAG rows per run and all raw/accepted counts reconciled with QC; all reference checksums identical. Accepted aligned query bases as a proportion of total sequenced bases: Cala2 HiSeq 0.03340%, Cala2 ONT 2.93265%, Noks1 HiSeq 0.92969%, Noks1 ONT 10.85140%. Six MAGs have >92% breadth in each ONT run. Historical Noks1 HiSeq has high breadth for Hpa-346 (99.78%, 16.78x) and Hpa-508 (97.19%, 15.64x), Hpa-609 (95.58%, 3.97x), Hpa-799 (79.04%, 1.73x), Hpa-523 (68.18%, 1.58x), whereas Hpa-387 is low (3.13%, 0.05x). Historical Cala2 breadth much lower; do not infer changes in absolute abundance or identical strain persistence across the different sequencing platforms, yields, filters and sample preparations. Closely related Methylophilus MAGs can competitively recruit reads. Use the normalized aligned-base proportion rather than directly comparing read-count fractions between different read lengths/platforms. The preliminary plotting script `scripts/plot_ham_mapping.py` generates a two-panel breadth and depth figure from the four-run file (or a complete seven-run file provided via --input).

Next: check disk space, retrieve the remaining three NovaSeq X runs SRR33638434, SRR33638550, SRR33638551 (23.211 GB total compressed, advertised) with the verified resumable fetch script, then map sequentially; review all 42 MAG/run rows and update figure, results text and supplementary methods as post-submission research. Preserve the exact submitted manuscript unchanged pending author/reviewer request.

## Status — 17 December 2026

The manuscript has been submitted to Access Microbiology. David requests continuing the mapping analysis to prepare evidence in case reviewers request it. SRR3254743 completed successfully (archived pilot QC and metrics); the other three initial panel runs are manifest-ready but completion has not been confirmed. Check their status before restarting. Once the initial panel is complete, consider the remaining three NovaSeq X runs to cover all seven registered inputs. Do not change the submitted version without review and author direction. Earlier deferred-work instructions are superseded.

Requested by David, 15 December 2026, for the next manuscript revision. This is a new analysis, not a claim that the student's unpublished mapping used identical software, reference panel or filters. Keep the student report/private draft out of Git.

## Scope

Use all seven SRA runs from [runs.tsv](runs.tsv), independently (five Illumina paired-end runs and two ONT single-end runs, including SRR33638550 which was not in the student report table). Keep original sample/isolate identifiers and do not pool runs or infer time effects. Use **raw, untrimmed** public read files as the denominator; do not silently substitute the historical Trim Galore or Filtlong filtered files.

The competitive reference consists of six non-redundant GenBank MAGs GCA_052173275.1, GCA_056989695.1, GCA_056989735.1, GCA_056989755.1, GCA_056989775.1, GCA_056989795.1, plus both deposited Hpa assemblies GCA_001414265.2 and GCA_001414525.2 as decoys. Hpa-800 is exactly the second chromosome of Hpa-799 and is deliberately excluded. The decoy panel is not an exhaustive environmental/host reference panel. The closely related Methylophilus genomes are evaluated competitively; ambiguous reads may be lost after filtering, not counted twice.

## Step 1: inventory raw inputs

From repository root after pulling:

```bash
python3 scripts/map_ham_reads.py --inventory
cat ham_workdir/mapping/read_manifest.tsv
```

Inventory requires only Python. It searches the project root, ham_workdir/reads, and optional `--reads-dir /path/to/reads` (repeatable) for accession-based FASTQ filenames with or without historic isolate prefixes. It does not select filtered or trimmed files, download data, or guess between duplicate candidates. Review paths and confirm actual raw SRA provenance. If a manifest already exists, discovery writes read_manifest.discovery.tsv instead of replacing it. Edit the main TSV with explicit absolute input paths and status ready after confirming provenance; if ONT raw data are unavailable, retrieve the exact registered SRA run using SRA Toolkit/ENA and retain the retrieval command. Do not change metadata or delete existing reads. Keep large read files and mapping products in ignored ham_workdir rather than Git.

## Step 2: install tools and pilot one run

```bash
conda create -n hpa-map -c conda-forge -c bioconda python=3.11 minimap2 pysam numpy seqkit
conda activate hpa-map
python scripts/map_ham_reads.py --threads 8 --run SRR33638434
cat ham_workdir/mapping/run_qc.tsv
cat ham_workdir/mapping/mag_metrics.tsv
```

Choose a verified ready Illumina run if that one is unavailable. Then test a ready ONT run (e.g. SRR34103947) with the same command and its accession. Run all seven after all input manifest rows are ready: `python scripts/map_ham_reads.py --threads 8`. Existing completed runs are skipped; explicitly use --force to rerun a run whose inputs or parameters have changed. Review results and provenance before reusing cached results.

The script uses the prior ham_workdir/catalogue.tsv and downloaded exact GenBank FASTAs (deposit_check fallback for the Hpa assemblies); it validates all eight expected total assembly lengths, prefixes contig IDs, saves per-contig sequence hashes and a combined reference SHA256. It independently counts FASTQ reads/bases using SeqKit and requires exact agreement with primary SAM records (including unmapped) before writing results. Each paired end counts as one read, not one fragment; no read can be assigned to more than one genome in the primary results. Secondary and supplementary alignments are ignored, and split reads are assessed on their primary alignment only. The script stores versions, input file SHA256, paths, exact command, logs and reference manifest; SAM is streamed and not retained. The first real-data pilot completed successfully with exact denominator checks; see the archived pilot QC and MAG metrics. ONT integration and remaining run results are not yet confirmed.

## Mapping endpoints and interpretation

- Mapper minimap2 paired-end short genomic preset sr for Illumina, map-ont for ONT.
- Unfiltered primary MAG recruitment: percentage of all sequenced reads with a primary hit to that MAG, including ambiguous/low-quality hits. Report as descriptive comparison only; not directly equivalent to independent per-MAG mapping in the historical student report.
- Conservative recruitment: MAPQ >=20 (exclude unavailable MAPQ 255), primary alignment covers >=80% of the query read, and estimated alignment identity >=95% for Illumina or >=85% for ONT, using 1 - NM/(M+I+D+=+X alignment columns). ONT threshold accounts for read-error differences; thresholds are operational rather than validated biological absence criteria. Inspect sensitivity if needed. No proper-pair requirement, PCR deduplication or per-base quality mask is imposed.
- For accepted reads report aligned query bases / all sequenced bases, in addition to reads / all sequenced reads. Coverage breadth at >=1x, >=5x and >=10x, and mean depth calculated over **all** MAG positions including zeros; count aligned reference bases (not deletions), and overlapping paired reads separately. Each multi-contig MAG is combined over its full assembly length.
- Inspect breadth together with mapped fraction, depth and coverage distribution. Sparse conserved-locus recruitment is not reliable evidence of whole-MAG presence. Avoid declaring absence from a zero result or assigning a fixed biological presence threshold before reviewing the data and possible detection limits. These are reference-specific DNA recruitment measures, not cell counts, species-level microbiome relative abundances or proof of viable bacteria.
- Samples used to assemble each MAG may recruit preferentially; cross-culture mapping reflects sequence similarity and sequencing effort as well as relative representation. Comparisons of different sequencing technologies/libraries are descriptive, not formal biological replicates.

## Outputs

`ham_workdir/mapping/mag_metrics.tsv`: six rows per completed run; eventually 42 rows. `run_qc.tsv` verifies total counts and categories. Per-run provenance.json, input_stats.tsv, minimap2.log and command.txt retain evidence. Once the run completes, archive vetted portable result tables (without private local paths) in docs and generate a manuscript panel showing run-by-MAG breadth and aligned-base fraction separately; preserve student attribution and the circulated v6 until feedback.

## Software reference leads

- Li H. Minimap2. Bioinformatics 2018, doi:10.1093/bioinformatics/bty191.
- SeqKit: confirm exact version and corresponding citation at manuscript revision.
- pysam and NumPy: record exact versions in provenance.

## Raw-input inventory and retrieval — 15 December 2026

David ran the inventory: no raw FASTQs found in the project root or ham_workdir/reads for any of seven runs (ONT R2 'found' simply means no second read file is required). The hpa-map conda environment installed minimap2 2.31, pysam 0.24.1, NumPy 2.4.6, SeqKit 2.14.0, Python 3.11.18; record actual runtime versions when mapping. New script scripts/fetch_ham_reads.py retrieves ENA file reports with instrument, accession, layout, read/base counts, URL, size and MD5; no downloads by default. Use `python scripts/fetch_ham_reads.py` to inventory availability and required disk space, then `python scripts/fetch_ham_reads.py --download SRR3254743` (or another verified run) for pilot. It validates layout, accession, technology, and available metadata; downloads selected raw FASTQ files via HTTPS into ham_workdir/reads; verifies size and MD5 before marking ready. Missing or unexpected file layouts are blocked, not silently dropped. Run mapping using `python scripts/map_ham_reads.py --manifest ham_workdir/mapping/ena_read_manifest.tsv --run SRR3254743 --threads 8`. Original discovery manifest is preserved. Once availability/disk space confirmed, `python scripts/fetch_ham_reads.py --all` retrieves remaining missing files; use the same explicit manifest for mapping. ENA metadata may also resolve the historical Illumina model for manuscript v7. If ENA files unavailable, retrieve via SRA Toolkit and document differences; do not mix provenance silently. Syntax and mate-order/checksum/layout fixture tests passed; real network/download not yet tested on the server. No manuscript edit.

### ENA accession namespace correction — 15 December 2026

Metadata retrieval succeeded for all seven runs, but first validation blocked downloads because secondary_study_accession contains SRP072057 (Cala2) and SRP072058 (Noks1), not PRJNA IDs. Server has 255 GB free; actual FASTQ sizes pending corrected report. Script fixed in 86aa888 to request study_accession as well and require the registered PRJNA plus only expected SRP alias if present. Synthetic tests accept correct and reject swapped project/study accessions. Next `git pull --ff-only; python scripts/fetch_ham_reads.py`; review instrument metadata and sizes, then pilot SRR3254743 download. No reads downloaded or mapping results yet.

### ENA metadata confirmed; HTTPS FASTQ connection blocked — 15 December 2026

The corrected metadata workflow succeeded for all seven runs. [Instrument and compressed-size summary](ham_run_platforms.tsv) records exactly the rounded values reported by David; total 134.701 decimal GB, with 255 GiB free before downloads. Older SRR3254743/SRR3254744 are Illumina HiSeq 2000 (correct v7 erroneous NovaSeq 2000), three newer Illumina runs NovaSeq X and both ONT runs PromethION. Pilot download of SRR3254743 failed with curl error 7 (ftp.sra.ebi.ac.uk port 443 connection failed); no FASTQ verified and no mapping performed; subsequent mapper readiness error is expected. Script now supports explicit --transport http or ftp for public ENA files, preserving size/MD5 verification and HTTPS metadata access. Syntax and transport fixture tests passed, network not yet tested. Try HTTP pilot after pull; if HTTP/FTP fail, use NCBI SRA Toolkit, verifying raw read layout and recording retrieval provenance; account for temporary extraction disk usage. No manuscript edit.

### Interrupted ENA transfers — 15 December 2026

HTTP fetched ~133 MB of SRR3254743 mate 1, then curl error 18 (partial file). FTP resumed successfully at byte 133085096 and transferred most of that file (~88% of remaining data), but again ended with error 18; the partial file remains on server. No verified FASTQ or mapping output yet. Script updated in 9cd9e21 to retry transient failures using up to 20 fresh curl invocations (each recalculates resume offset), bounded backoff, stall timeout and size/MD5 promotion checks. Mocked interrupted-download/resume test and syntax check passed. Next `git pull --ff-only` then `python scripts/fetch_ham_reads.py --download SRR3254743 --transport ftp`; preserve .part file. Chain mapping with && or run it only after download success. If repeated interruptions do not converge, reassess transfer route or SRA Toolkit. No changes to private manuscript.

### Unresponsive FTP retries — 15 December 2026

David reported retry at 7,372,673,024 of 8,352,125,130 bytes for first SRR3254743 mate, with connection timeout (curl 28) and no progress on next attempt initially. Current partial represents 88.27% of mate 1; keep it. Script now stops after three consecutive attempts without new bytes (commit 29e37de), retaining partial data; mocked fixture verified. Allow active transfer to complete if progressing; otherwise Ctrl-C, pull and retry explicitly via HTTP or FTP; do not start mapping until verified. If both paths remain unresponsive, use smaller SRR33638550 (3.917 GB total compressed) as alternate pilot, or switch to SRA Toolkit with disk-space check, exact accession/layout and separate provenance. No MAG mapping completed.

### First pilot FASTQs both verified; mapping started — 15 December 2026

David reports ENA FTP completed SRR3254743 mate 2 and verified MD5 0ee2b04febb9deb0c6c856758f4da22c; mate 1 had already verified. Subsequent transient HTTP 504/500 during ENA metadata requests did not prevent manifest creation or pilot mapper startup. SeqKit processed both FASTQs successfully. Script then hashes the input files and streams minimap2 alignment records, with stderr to ham_workdir/mapping/SRR3254743/minimap2.log; silent terminal is expected. Monitor `tail -f ham_workdir/mapping/SRR3254743/minimap2.log` in a separate terminal, inspect process CPU activity. Do not interrupt a running successful pilot solely for silence. Added stage and every-five-million-primary-read progress messages for future runs (fd24ca4, syntax checked, metrics unchanged). Pull only after current job finishes. No mapping result yet supplied.
