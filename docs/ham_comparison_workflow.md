# HAM comparison — resume here

Goal: compare bacterial MAGs from Cala2 and Noks1 against Goossens et al. (2023), doi:10.1038/s41564-023-01502-y.

## Run from repository root

```bash
conda create -n hpa-ham -c conda-forge -c bioconda ncbi-datasets-cli skani python unzip
conda activate hpa-ham
bash scripts/run_ham_comparison.sh
```

Outputs in ham_workdir: catalogue.tsv, query.list, reference.list, versions.txt, ham_ani.tsv. Review candidate taxonomy; missing ANI pairs are not zero. Report both aligned fractions. The scripts are committed but have not been executed against real genomes. No ANI or independent completeness results yet. Keep downloaded FASTAs out of Git. Use a fresh working directory for refreshed downloads.

## Evidence and remaining tasks

- Noks1 screenshot records six bacterial assemblies; indexed NCBI BioProject page corroborates five named entries. SAMN50022551 identifies Hpa-387 as Noks1-387 and derived from SRR34108134 and SRR33638551.
- Cala2 and comparator project inventories still require local download. Goossens et al. specify PRJNA1011284.
- Reconcile Hpa-346 with Noks1_721 using sequence comparisons, not labels. Recover assembly/circularisation records and assess MAG completeness and contamination (CheckM2 or equivalent). NCBI complete genome status is not independent quality assessment.
- Recover student mapping evidence and denominators. Do not sum per-MAG mapping percentages or infer temporal trends. For near-identical genomes, confirm using base-level alignment and SNP counts; approximate ANI alone does not establish clonality.
- Relevant follow-up: doi:10.1093/ismejo/wrag016 (2026), infection-driven HAM recruitment and soil-mediated transmission; not evidence of protection by our MAGs.
- Update manuscript and handover after results. Current Word v2 draft remains private and provisional.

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

## Targeted Acidovorax comparison — 15 December 2026

The previously unreported Hpa-609 comparisons have now been resolved by David's local skani dist run using the existing GenBank packages and seven Acidovorax comparator genomes from PRJNA1011284 (selected by catalogue organism name; five WCS2018Noco2 isolates and two WCS2018Cala2 isolates). Command: `skani dist --rl ham_workdir/acidovorax_refs.list --ql ham_workdir/hpa609.list --slow -s 70 --min-af 5 -t 8 -o ham_workdir/acidovorax_ani_sensitive.tsv`. Hpa-609 (GCA_056989755.1) returned ANI 82.19–82.36%, aligned fraction of references 33.56–34.26%, and aligned fraction of Hpa-609 23.99–24.37%; all seven values archived in [sensitive ANI results](ham_acidovorax_ani_sensitive.tsv). Results are separately archived from the default-parameter comparison. The low ANI and limited alignment strongly support a divergent lineage, not the same species as the cultured comparator genomes. Do not attribute the prior missing result to a particular skani filter without testing. The sensitive-mode ANI is estimated over aligned regions, not whole-genome identity. Hpa-609 affiliation to ASV a4065 is unresolved; next compare all full-length 16S rRNA copies and the exact published ASV sequence (or the matching amplicon region, explicitly distinguishing these approaches). Consider taxonomic placement against type/reference genomes and independent alignment if warranted. Update manuscript Methods, Results and ANI/AF figure with clearly marked sensitive-mode results at next revision; preserve circulated v6.

## 16S comparison ready to run — 15 December 2026

New script `scripts/compare_acidovorax_16s.py` uses the eight cached GenBank assemblies listed in the sensitive ANI table and catalogue. Run from repository root:

```bash
conda create -n hpa-rrna -c conda-forge -c bioconda python=3.11 barrnap=0.9 blast
conda activate hpa-rrna
python scripts/compare_acidovorax_16s.py --threads 8
cat ham_workdir/acidovorax_16s/16s_copies.tsv
cat ham_workdir/acidovorax_16s/hpa609_vs_refs.tsv
```

Outputs include per-assembly GFF and logs, predicted copy counts, copy coordinates/lengths, version record, FASTAs, and best local BLAST alignment per reported copy pair with identity and both coverage values. Syntax and reverse-strand extraction smoke-tested; not yet executed on the real genomes. Treat fragmented 16S hits and missing copies cautiously. The published exact ASV sequence has not yet been identified; once verified, pass `--asv PATH_TO_FASTA` to compare it against all predicted copies. An exact amplicon match is not equivalent to genome-wide species identity. Do not infer ASV identity solely from full-length 16S comparisons. No changes to circulated v6.

## Acidovorax 16S comparison completed — 15 December 2026

David ran scripts/compare_acidovorax_16s.py successfully in hpa-rrna. Barrnap predicted three 1,525-bp 16S copies in Hpa-609 and one 1,529-bp copy in each of seven draft comparator assemblies (predicted assembly counts, not proof of biological copy number in the cultured isolates). All 21 reported Hpa-609-to-reference BLASTN alignments covered 100% of both predicted sequences, with 97.384% identity, 1,529 alignment columns, 36 mismatches and one gap opening (four gap columns inferred from lengths). Identical alignment statistics do not prove the three query copies or seven reference copies are individually sequence-identical; compare FASTA strings if needed. Results archived in [copy counts](ham_acidovorax_16s_copies.tsv) and [BLAST table](ham_acidovorax_16s_blast.tsv). Confirm software versions from ham_workdir/acidovorax_16s/versions.txt. Full-length 16S divergence is consistent with ANI 82.19–82.36%; it does not establish whether the shorter Goossens a4065 ASV sequence is identical. Their 2023 article cites Zenodo doi:10.5281/zenodo.8307753 for code and postprocessed amplicon data; the archive could not be opened via web search. Inspect its files from the server (Zenodo API https://zenodo.org/api/records/8307753), verify exact ASV-to-sequence mapping and run script with --asv once available. If unavailable, compare amplicon region using documented primer sequences and label that result an inferred region comparison, not exact ASV identity. Preserve v6, incorporate verified new results in next revision.

## 16S software and published archive provenance — 15 December 2026

David confirmed barrnap 0.9 and BLASTN 2.17.0+ (package build 22 August 2026) from versions.txt. Zenodo API metadata for record 8307753 was successfully retrieved on the server as ham_workdir/goossens_zenodo.json. It identifies the authors' repository [pimgoossens/Hpa_associated_microbiomes](https://github.com/pimgoossens/Hpa_associated_microbiomes) and the archived file `pimgoossens/Hpa_associated_microbiomes-Goossens_Spooren_Hpa-associated_microbiomes_2023-09-01.zip` (100,471,291 bytes). Repository README accessible but GitHub code search returned no ASV hits. Next download the versioned archive via the API metadata files[0].links.self and inspect its filenames/ASV metadata; a4065 sequence still unverified. Keep the large archive in ham_workdir, not in Git. No manuscript changes yet.

## Exact published Acidovorax ASV sequence recovered — 15 December 2026

The Zenodo archive extracted listing confirms GitHub revision ca54987. Using the original repository at that revision, Figure_1/Data/ASV_list_core_Hpa_enriched_Tax2.txt identifies a40651859fbc083e4c97aaf60b733a63 as an enriched Acidovorax ASV. The exact 427-nt representative sequence is identical in Figure_1/Data/Exp1_ASV_table_min107_rep_seqs.fasta and Figure_6/Data/runsMerged_SBL_JellePim_16S_trimmed_rep_seqs_NoNonsense_min5Sample_min246CountPerASV.fasta at that revision. Archived as [goossens_asv_a4065.fna](goossens_asv_a4065.fna) with source attribution: Goossens et al., doi:10.1038/s41564-023-01502-y, Zenodo doi:10.5281/zenodo.8307753, https://github.com/pimgoossens/Hpa_associated_microbiomes/tree/ca54987. Next run `python scripts/compare_acidovorax_16s.py --threads 8 --asv docs/goossens_asv_a4065.fna` in hpa-rrna and inspect `ham_workdir/acidovorax_16s/asv_vs_16s.tsv` for 100% ASV coverage, identity, mismatches and gaps across all predicted copies. Exact ASV match status remains pending. Preserve v6.
