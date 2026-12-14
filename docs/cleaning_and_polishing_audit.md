# Cleaning and polishing audit

14 December 2026. Source: archived NCBI contamination reports, exclusion lists, commands and Pypolca logs. This is a report-level audit, not a new sequence-level screen.

## Submission identifiers

| Isolate | BioProject | BioSample (archived NCBI report) | Submission at cleaning stage | WGS project |
|---|---|---|---|---|
| Cala2 | PRJNA297499 | SAMN04124420 | SUB15471556 | LKIA00000000 |
| Noks1 | PRJNA298674 | SAMN04161522 | SUB15470772 | LLKM00000000 |

The WGS project identifiers also appear in the 2018 paper (https://doi.org/10.3389/fpls.2018.00265). Noks1 v2 is listed at https://www.ncbi.nlm.nih.gov/bioproject/298674. Cala2 BioSample is verified from the archived submission header, not a fresh live record.

## Cleaning

Sources: [Cala2](../Cala2.07.cleaning/) and [Noks1](../Noks1.06.cleaning/). Counted tab-delimited sequence rows in Contamination.txt and compared exclusion identifiers with contigs_for_removal.txt. Each exclusion set matches exactly; every remaining-contamination identifier is included.

| Screen category | Cala2 records | Cala2 bp | Noks1 records | Noks1 bp |
|---|---:|---:|---:|---:|
| Prokaryotic | 18 | 11,100,745 | 36 | 38,463,208 |
| Plant | 8 | 235,782 | 27 | 360,526 |
| Fungal | 1 | 18,049 | 2 | 36,016 |
| Animal | 0 | 0 | 1 | 9,493 |
| Mitochondrial | 14 | 39,355 | 40 | 37,321 |
| Total exclusion | 41 | 11,393,931 | 106 | 38,906,564 |
| Terminal adaptor trim (separate) | 11 | 354 | 10 | 334 |

Lengths are those reported by NCBI, not independently measured. Categories are screening assignments, not proof of organism identity or biological association. The local SeqKit commands exclude whole records from Pypolca-corrected FASTA; they do not explicitly trim adaptor matches. NCBI reports automatic removal/terminal trimming in its modified submission FASTA. Therefore even a small difference between archived and deposited files is plausible. Verify exact sequence identity and, if different, investigate whether terminal trimming explains it; do not presume equivalence. The reported Cala2 contig_9 length is 646,952 bp with a flagged terminal 24 bp adaptor span, potentially affecting published N50.

## Pypolca

| Metric from pre-polishing report | Cala2 | Noks1 |
|---|---:|---:|
| Input assembly bp | 83,688,890 | 111,004,048 |
| Substitution errors reported | 14,761 | 53,034 |
| Insertion/deletion errors reported | 9,371 | 25,684 |
| Estimated pre-polishing QV | 35.4 | 31.49 |

Both logs confirm Pypolca 0.3.1, careful mode, min_alt 4, min_ratio 3, Samtools 1.21, FreeBayes 1.3.6 and BWA 0.7.18-r1243-dirty. The Cala2 run completed 19 July 2025 and Noks1 18 July 2025. Input reads are SRR33638434 and SRR33638551 respectively. Sources: [Cala2 report](../Cala2.07.pypolca/pypolca.report), [Cala2 log](../Cala2.07.pypolca/pypolca_1752909717.2078326.log), [Noks1 report](../Noks1.06.pypolca/pypolca.report), [Noks1 log](../Noks1.06.pypolca/pypolca_1752843226.811504.log).

These are polisher-reported pre-polishing discrepancies, not independently validated errors or final assembly quality estimates. Do not interpret them as measured post-polishing accuracy, especially with diploid and mixed-organism input. The difference between pre-polishing input length and cleaned output length includes both polishing and cleaning; do not equate it with excluded sequence length.
