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

## Successful first ANI run — 14 December 2026

NCBI Datasets 18.42.0 and skani 0.4.0 (learned ANI mode). Downloads returned 3, 12 and 62 records for PRJNA297499, PRJNA298674 and PRJNA1011284 respectively, including paired GenBank/RefSeq records. Retaining GCA only gives seven query bacterial assemblies (one Cala2, six Noks1) and 31 comparator assemblies. The 15 reported GCA-to-GCA comparisons are archived in [ham_ani_genbank.tsv](ham_ani_genbank.tsv). Hpa-346 matches all 13 Xanthomonas references (12 at 100.00% estimated ANI, one at 99.99%; AF reference 100%, AF query 96.57–99.91%). Hpa-799 vs WCS2017Hpa-17: 99.99% ANI, AF reference/query 98.09/97.88%. Hpa-800 vs same reference: 99.92% ANI, AF 26.41/98.82%; 1.392 Mb query may be incomplete or redundant with Hpa-799; investigate before counting independent genomes. No other GCA comparisons reported, not evidence of absence or zero ANI. No Methylophilus or Pseudomonas reference genomes in this comparator project. Acidovorax references present but no reported match. skani rounded estimated ANI is not proof of zero SNPs.

Catalogue helper updated to exclude GCF from lists while retaining metadata. Next: rerun cached workflow; compare Hpa-799 vs Hpa-800 and Cala2 vs Noks1 Methylophilus directly, check local Noks1_721 sequence against Hpa-346, then assess completeness and confirm near-identical matches via base-level alignment. Do not redownload completed packages. Manuscript draft v2 predates these findings.

## Within-project ANI results — 14 December 2026

Revised cached workflow ran successfully with seven GCA query assemblies and 31 GCA comparator assemblies. skani 0.4.0 learned ANI mode. Within-project all-by-all comparisons returned seven self matches and two distinct non-self pairs in both orientations. Hpa-523 (Cala2, GCA_052173275.1) versus Hpa-508 (Noks1, GCA_056989795.1): ANI 96.80%, AF 83.80% and 88.09%, consistent with same species but distinct strains. Hpa-799 (GCA_056989775.1) versus Hpa-800 (GCA_056989815.1): ANI 100.00%, AF 26.69% and 100.00%. Strong evidence of redundancy, potentially the second chromosome of Hpa-799; exact sequence equivalence, circular rotation/orientation and source contig provenance must be checked before requesting any NCBI correction. Seven deposits do not necessarily represent seven independent bacterial genomes. Do not suppress or alter records until verified and author approved. Next compare the individual Hpa-799 replicons to Hpa-800 at base level, reconcile Hpa-346 versus Noks1_721, and assess independent MAG quality. The Word v2 draft is not updated yet.

## Exact Hpa-800 redundancy resolved — 14 December 2026

Local comparison of downloaded GenBank FASTAs confirmed CM168028.1 (Hpa-799 chromosome 2, 1,392,249 bp) and CM168030.1 (Hpa-800, 1,392,249 bp) are exactly identical without rotation or reverse complementation. Hpa-799 chromosome 1 CM168027.1 is 3,829,367 bp and is not equivalent. Retain GCA_056989775.1 as the two-chromosome assembly; exclude GCA_056989815.1 from independent genome counts and primary ANI figure. Seven deposits represent six non-redundant assembly resources (one Cala2, five Noks1). Recommend author request NCBI suppression of redundant assembly/nucleotide record; no NCBI action taken. Next: verify Hpa-346 versus Noks1_721, assess MAG quality and confirm very high estimated ANI with base-level alignment. Figure plan: focal MAG-to-Goossens ANI and reciprocal AF panels, plus within-project Methylophilus comparison; retain missing comparisons as not reported. Word v2 remains superseded by these findings.

## Provenance resolved and NCBI correction requested — 14 December 2026

David reports sending the NCBI email requesting suppression of redundant Hpa-800 (GCA_056989815.1, CM168030.1); response/action pending, not yet confirmed. Local FASTA comparison confirms Noks1.bacterial_contigs/bacterial.contig_721.fasta.gz and deposited Hpa-346 GCA_056989695.1 chromosome CM168024.1 are exactly identical, 5,301,905 bp each, without rotation or reverse complementation. Thus student report Noks1_721 maps directly to deposited Hpa-346 sequence (mapping statistics still require primary evidence/denominator checks). Six non-redundant bacterial resources remain. Next: publication ANI/AF figure, MAG QC, base-level validation of near-identical HAM genomes, and manuscript v3. Do not treat suppression as complete until confirmed.

## CheckM2 assessment completed — 14 December 2026

All six non-redundant GenBank MAGs completed CheckM2 successfully with eight threads, neural network specific model, translation table 11. All have estimated completeness 100%; estimated contamination ranges 0.04–1.99%. Full user-reported quality table: docs/ham_checkm2_quality.tsv (repository-root relative). CheckM2 version and database version/path still need recording. These meet MIMAG numerical completeness/contamination criteria; formal high-quality classification also requires rRNA and tRNA assessment. CheckM2 predicted CDS counts are not final public annotation counts. Hpa-800 excluded after exact duplicate verification; NCBI suppression pending. Next: verify archived ANI table against fresh GenBank-only output, generate publication ANI/AF figure, perform base-level validation of close matches, and prepare manuscript v3.

## CheckM2 software/database provenance — 14 December 2026

Confirmed installed versions: CheckM2 1.1.0, DIAMOND 2.2.8, Prodigal 2.6.3. `checkm2 database --current` reports CheckM2_database/uniref100.KO.1.dmnd. Database filename confirmed; checksum and independently verified database release metadata not yet recorded. Assessment completed with eight threads. The compact GenBank-only skani output supplied by David exactly matches all 15 rows of docs/ham_ani_genbank.tsv. Figure generation script scripts/plot_ham_ani.py committed (d363d2a9ab481cf2bc2eacb3713ab9a6c89cde45); excludes Hpa-800, includes 13 Xanthomonas, one Sphingobium and one within-project Methylophilus comparison. Refined PNG/SVG supplied in chat; the refined layout is not yet committed. Next substantial analysis: base-level whole-genome comparison of Hpa-346 with GCA_031843665.1, GCA_031843685.1 and GCA_036668155.1; Hpa-799 with GCA_031843765.1. Quantify one-to-one aligned lengths, SNPs and indels; do not infer exact identity from rounded skani ANI. Then prepare private Word manuscript v3, including figure and six non-redundant bacterial genome resources. NCBI Hpa-800 suppression request remains pending.

## MUMmer comparisons completed — 14 December 2026

MUMmer 4.0.1, nucmer --maxmatch -t 8, delta-filter -1, show-coords -THrcl, show-snps -ClrTH, dnadiff -d filtered delta. Four reports summarized in docs/ham_mummer_comparisons.tsv (root relative). MAG was reference. Hpa-346 versus three published Xanthomonas genomes: mean identity 99.9884–99.9899%, MAG aligned bases 99.7549–99.7946%, comparator aligned bases 99.4669–99.8028%, TotalSNPs 32–35. Hpa-799 vs WCS2017Hpa-17: mean identity 99.9745%, aligned bases 97.9143/98.1603%, TotalSNPs 981. Reported TotalGSNPs also retained; do not treat them as synonymous with TotalSNPs. Summed alignment lengths exceed unique covered bases in reports, so do not infer nonoverlapping SNP distances or use summed lengths for coverage. Fragmentation and repeats may affect results; variants are assembly differences, not read-validated biological SNPs. Do not interpret fragmentation-driven rearrangement estimates as biological structural variants. No additional major analysis needed before coauthor draft; retain pending NCBI suppression, sample/annotation provenance and historical read mapping caveats.
