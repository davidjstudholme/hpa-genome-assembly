# Bacteria recovered alongside Hpa

[Assembly overview](../README.md) · [Cala2 bacterial records](../Cala2.07.bacterial_contigs/) · [Noks1 bacterial records](../Noks1.bacterial_contigs/)

Five bacterial metagenome-assembled genomes (MAGs) in a companion project report represent four genera. **All four genera appear in Figure 1f of Goossens et al. (2023)** among bacteria enriched on Arabidopsis plants inoculated with Cala2 and Noco2. The project here concerns Cala2 and **Noks1**. Noco2 and Noks1 are distinct isolate names.

| Genus reported | Local MAG labels | Published amplicon sequence variants (ASVs), Fig. 1f |
| --- | --- | --- |
| *Methylophilus* | Hpa_523 (Cala2), Noks1_508 | e50db |
| *Acidovorax* | Noks1_609 | a4065, 52948 |
| *Xanthomonas* | Noks1_721 | a0e1a |
| *Sphingobium* | Noks1_799 | ed6be |

The MAG labels come from Table 2 of the project report. Spelling follows the genus names in the paper. The published ASV codes refer only to the paper. No local MAG has been assigned to one of those ASVs here. The five MAGs are the report’s selected set, not a count of every bacterial file in the archive.

## Where the observations differ

Goossens et al. identified *Xanthomonas* a0e1a among the four ASVs enriched across all four cultures in their two-location comparison (Fig. 2). The local report instead shows a strong contrast between isolates. Its Table 2 reports 5.53% and 0.49% of reads mapping to Noks1_721 in the newer and older Noks1 libraries, compared with 0% and 0.01% in Cala2. The table flags both Cala2 samples as negative despite the small non-zero value. The defensible description is little or no mapping to that MAG in Cala2. This cannot exclude other members of the genus.

The report compares four Illumina libraries identified in the [run register](runs.tsv). Read mapping to individual MAGs and phyllosphere amplicon relative abundance have different denominators. The MAG percentages should not be summed as independent contributions. The report also cites Goossens et al., so the comparison is descriptive. The shared genera do not demonstrate strain identity, physical association with spores, or a protective effect in these samples.

## Published comparison

Goossens P et al. (2023). [Obligate biotroph downy mildew consistently induces near-identical protective microbiomes in Arabidopsis thaliana](https://doi.org/10.1038/s41564-023-01502-y). *Nature Microbiology* **8**, 2349–2364. Figures 1 and 2 describe amplicon enrichment. Figure 3 examines seven previously published Hpa metagenomes.

## Deposited bacterial resources (scope expanded 14 December 2026)

The author-supplied NCBI BioProject PRJNA298674 screenshot lists six bacterial assemblies, all classified by NCBI as complete genomes, alongside the Noks1 oomycete. See [accession catalogue](bacterial_deposits.tsv). These six deposits span five genera, all represented in Goossens et al. Fig. 1f; three (Acidovorax, Sphingobium, Xanthomonas) include the core ASVs in Fig. 2e. The screenshot gives Hpa-346 as Xanthomonas dyei, whereas the student report examined Noks1_721. Do not equate these records without sequence comparison. The Cala2 bacterial deposits require a full BioProject inventory; Hpa-523 is reported in the student project. The six listed deposits are not the same set as the five MAGs selected for read mapping. NCBI records have not been independently retrieved in this update.

Goossens et al. also reanalysed seven earlier Hpa metagenomes, including Cala2, and found evidence of multiple HAM genomes (Fig. 3). Thus comparison with historical Cala2 is not independent of all their data. Their deposited bacterial reference genomes are in PRJNA1011284. Prioritise pairwise ANI with aligned fraction against these reference genomes, especially Xanthomonas, Acidovorax and Sphingobium, and reconcile local MAG identifiers with GenBank accessions. Genus overlap is supported now; strain-level identity and protective effects are not demonstrated for our MAGs.

## HAM comparison progress — 14 December 2026

[Run instructions and resume point](ham_comparison_workflow.md). Noks1 screenshot catalogue committed; five named entries independently corroborated by indexed NCBI project page. Cala2 and comparator inventory pending local download. Scripts run_ham_comparison.sh and catalogue_ham_genomes.py committed but not yet executed against real genomes. Next: run workflow, review catalogue and ANI/AF, reconcile Hpa-346 vs Noks1_721, then assess MAG quality and recover mapping evidence. No new ANI values yet. See also 2026 follow-up doi:10.1093/ismejo/wrag016.
