# *Hyaloperonospora arabidopsidis* genomes of Cala2 and Noks1

This repository documents two assemblies of the Arabidopsis downy mildew oomycete (Hpa). It also preserves evidence of [bacteria recovered alongside Hpa](docs/associated_bacteria.md). All four bacterial genera reported in a companion project appear in a published survey of Hpa-associated microbiota.

[Exeter 11671 · Cala and Nox](exeter-11671/README.md) documents library-level QC and duplicated Nanopore statistics across flow-cell labels.

## Assembly comparison

The main change relative to the earlier drafts is contiguity. With a consistent 500 bp minimum, N50 increased **27.2-fold for Cala2** and **38.6-fold for Noks1**. Both earlier drafts and both cleaned assemblies had 99 complete BUSCO markers out of 100.

| Assembly | Total bp, all records | Records ≥500 bp | N50 (bp) ≥500 bp | Complete BUSCOs |
| --- | ---: | ---: | ---: | ---: |
| [Cala2 v1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_001414265.1/) | 70,257,463 | 9,278 | 23,816 | 99/100 |
| [Cala2 cleaned FASTA](final_assemblies/Cala2.assembly.cleaned.fasta.gz) | 72,288,042 | 346 | 646,952 | 99/100 |
| [Noks1 v1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_001414525.1/) | 74,456,230 | 12,086 | 19,328 | 99/100 |
| [Noks1 cleaned FASTA](final_assemblies/Noks1.assembly.cleaned.fasta.gz) | 72,075,754 | 338 | 746,920 | 99/100 |
| [Emoy2 reference](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000173235.2/) | 78,380,535 | 2,496 | 339,722 | 98/100 |

[All nine assemblies (TSV)](docs/assembly_metrics.tsv) · [Accessions and measurement notes](docs/assembly_records.md) · [Bacterial comparison](docs/associated_bacteria.md)

[Manuscript handover](RESEARCH_HANDOVER.md) · [Paired assembly comparisons](docs/paired_comparisons.tsv)

## Bacterial MAG read recruitment

All seven public sequencing runs were mapped competitively against six bacterial MAGs and both oomycete reference assemblies. The [completed analysis](docs/ham_mapping_results.md) includes the full results, mapping protocol, three-panel coverage/raw-depth/normalised-depth heatmap and reproducibility instructions.

[Mapping figure](figures/ham_mapping_seven_runs.svg) · [Per-MAG results](docs/ham_mapping_seven_run_mag_metrics.tsv) · [Run-level QC](docs/ham_mapping_seven_run_qc.tsv) · [Normalised depth](docs/ham_mapping_seven_run_normalised_depth.tsv)

## Historical heterozygosity study

The [illustrated archive and new sensitivity analysis](heterozygosity/) compare Cala2, Noks and Emoy2 on a historical reference. The [research plan](RESEARCH_HANDOVER.md#heterozygosity) separates this evidence from the current assemblies.

The [related oomycete scripts](https://github.com/davidjstudholme/heterozygosity) include an Emoy2 histogram and document differences between the original methods account and the archived Perl code.

## Start here

| Resource | Contents |
| --- | --- |
| [Final assemblies](final_assemblies/) | Retained final assembly files |
| [Commands](commands.sh) | Historical read retrieval and assembly workflow |
| [Cala2 assemblies](Cala2.assemblies/) / [Noks1 assemblies](Noks1.assemblies/) | Alternative assemblies |
| [Cala2 BUSCO](Cala2.busco/) / [Noks1 BUSCO](Noks1.busco/) | Completeness assessment |
| [Cala2 Mash heatmap](Cala2.mash_heatmap.png) / [Noks1 Mash heatmap](Noks1.mash_heatmap.png) | Assembly comparisons |
| [Trycycler environment](trycycler_env.yaml), [BUSCO environment](busco_env.yaml), [Mash environment](mash_env.yaml) | Recorded software environments |

## Reproducibility

The command record includes machine-specific paths, file removal and manual assembly decisions. Review it before rerunning; it is not an unattended pipeline. Distinguish intermediate assemblies from the selected final sequences. Record accession versions and assembly provenance when reusing these data.

## Manuscript preparation

[Submission roadmap and deposit verification](docs/submission_roadmap.md)

Target: *Access Microbiology*, Technical Resource. The manuscript remains author-held; public analyses and reproducibility resources are documented independently.

---

[David J. Studholme](https://github.com/davidjstudholme) · [Research catalogue](https://github.com/davidjstudholme/davidjstudholme/blob/main/RESEARCH_CATALOGUE.md)
