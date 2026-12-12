# Assembly records and measurement notes

[Overview](../README.md) · [Nine-assembly comparison](assembly_metrics.tsv) · [Run register](runs.tsv)

| Isolate | BioProject | GenBank assembly listed in the draft | Oxford Nanopore | Illumina |
| --- | --- | --- | --- | --- |
| Cala2 | [PRJNA297499](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA297499) | [GCA_001414265.2](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_001414265.2/) | SRR34103947 | SRR3254743, SRR33638434 |
| Noks1 | [PRJNA298674](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA298674) | [GCA_001414525.2](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_001414525.2/) | SRR34108134 | SRR3254744, SRR33638550, SRR33638551 |

The project draft supplies these associations. All seven run identifiers occur in the [command archive](../commands.sh). Retrieval does not establish which reads contributed to every analysis. The measurements here describe the cleaned files named in the archived reports. Identity with the version 2 GenBank downloads has not been checked.

## Why the counts differ

The [nine-assembly QUAST report](../final_assemblies/quast_results/results_2025_07_19_13_30_09/report.tsv) includes totals across all input records. Its [log](../final_assemblies/quast_results/results_2025_07_19_13_30_09/quast.log) specifies a 500 bp minimum for the main statistics. All 346 Cala2 records meet that threshold. Of 343 Noks1 records, 338 qualify. The five shorter records account for 2,091 bp. QUAST record counts and BUSCO's gap-split contig counts can also differ for scaffolded references.

BUSCO 6.0.0 used 100 markers from `stramenopiles_odb10`. Both cleaned assemblies have 98 single-copy markers, one duplicated marker, none fragmented and one missing. Marker recovery alone cannot establish sequence accuracy, freedom from contamination or completeness of any particular gene family.

## Verify the table offline

The [summary script](../scripts/summarise_archive.py) reads the QUAST table and one BUSCO JSON summary per assembly in [final_assemblies](../final_assemblies/). It checks total lengths and marker counts. From the repository root, run the following with Python 3. No diff output means the table matches.

```bash
python3 scripts/summarise_archive.py | diff -u docs/assembly_metrics.tsv -
```
