# Improved genome assemblies of *Hyaloperonospora arabidopsidis* isolates Cala2 and Noks1 and their associated bacteria

Working text, 14 December 2026. Technical Resource proposed for *Access Microbiology*. This is a public evidence-based text module, not a replacement for the author-held private manuscript. Bracketed notes are editorial tasks, not findings.

## Authors

The author team confirmed by David on 14 December 2026 comprises Mahmut Tör (University of Worcester), Tsz Yau Wong (University of Exeter; middle author), and David J. Studholme (University of Exeter). Confirmed byline: Tsz Yau Wong, Mahmut Tör, David J. Studholme (corresponding author). Confirm affiliations and contributions before submission.

## Abstract

*Hyaloperonospora arabidopsidis* is an obligately biotrophic oomycete pathogen of *Arabidopsis thaliana* and a model for studying plant immunity. We generated more contiguous genome assemblies of isolates Cala2 and Noks1 using Oxford Nanopore reads and Illumina short-read polishing. The deposited assemblies span 72.29 and 72.08 Mb, respectively. Relative to the previous isolate-matched assemblies, N50 increased from 23.8 to 647.0 kb for Cala2 and from 19.3 to 746.9 kb for Noks1 (minimum sequence length 500 bp). All four assemblies contained 99 of 100 complete stramenopile BUSCO markers. Bacterial genomes recovered from the same datasets were deposited separately. Six bacterial assemblies listed under the Noks1 BioProject represent five genera previously reported in Hpa-associated microbiota. These resources support comparative studies of the pathogen and its associated microbiota. 

## Data summary

The project records identify Cala2 with BioProject PRJNA297499 and assembly GCA_001414265.2, and Noks1 with PRJNA298674 and GCA_001414525.2. The Noks1 BioProject publicly lists version 2 and BioSample SAMN04161522 (checked 14 December 2026). Archived NCBI contamination reports identify the Cala2 BioSample as SAMN04124420 and confirm SAMN04161522 for Noks1. Verify live Cala2 record, all run metadata and public accessibility; see [run register](runs.tsv). Workflow records and assessment summaries are available at https://github.com/davidjstudholme/hpa-genome-assembly. Cite a stable release or commit at submission.

## Introduction

The Arabidopsis–Hpa pathosystem has been widely used to examine genotype-specific plant immunity. The Emoy2 genome provided an early foundation for investigating oomycete obligate biotrophy (Baxter et al., 2010). Cala2 and Noks1 are particularly relevant because genetic studies using these isolates have examined the basis of race-specific interactions (https://doi.org/10.3389/fpls.2018.00265; https://doi.org/10.1111/nph.19790). The 2018 study also reported PCR-based gap filling at a locus in the Emoy2 assembly, illustrating the practical limitations of fragmented genomic resources. The 2024 study explicitly used the earlier Cala2 and Noks1 assembly accessions GCA_001414265.1 and GCA_001414525.1. Existing assemblies of these isolates are fragmented. Here we describe updated long-read-based assemblies and assess their contiguity and conserved gene representation against the previous isolate-matched drafts.

Goossens et al. (2023) demonstrated recurrent Hpa-associated microbiota (HAM) in Cala2 and Noco2 cultures and detected related bacteria in historical metagenomes, including Cala2. We also catalogue bacterial genomes recovered alongside the two oomycete isolates and assess taxonomic overlap with that study.

## Methods

### Sequencing and assembly

[Recover source material, propagation, DNA extraction, library preparation, sequencing instruments and verified yield from primary records. Do not infer isolate identities from facility library suffixes.]

The archived commands document retrieval of sequencing reads from SRA. Nanopore runs SRR34103947 (Cala2) and SRR34108134 (Noks1) were filtered using Filtlong (minimum length 1000 bases, keep percent 95). Trycycler subsample was used to generate 12 read subsets per isolate with an estimated genome size of 80 Mb. Independent assemblies were generated with Flye using the nano-hq option. BUSCO assessment and pairwise Mash comparisons were used to characterise alternative assemblies. The archived polishing commands identify assembly 07 for Cala2 and assembly 06 for Noks1 as the selected inputs; the rationale for selection requires confirmation. Trycycler was used for subsampling, not demonstrably for consensus assembly.

The selected assemblies were polished with Medaka using filtered long reads and model r1041_e82_400bps_sup_v4.3.0. Paired Illumina reads from SRR33638434 and SRR33638551, respectively, were processed with Trim Galore (quality threshold 30) and used for short-read polishing with Pypolca in careful mode. Archived environment snapshots list Flye 2.9.5, Trycycler 0.5.5, Medaka 2.0.1 and Pypolca 0.3.1; the two Pypolca execution logs independently confirm version 0.3.1 and careful mode (min_alt 4, min_ratio 3). Confirm other actual execution versions against logs.

### Cleaning and assessment

The cleaning command records show exclusion of listed sequences from the polished assemblies with SeqKit. The exclusion lists match the archived NCBI screen's whole-record exclusion sets exactly (41 records for Cala2 and 106 for Noks1), including mitochondrial and foreign-organism assignments. NCBI also reported terminal adaptor matches in 11 and 10 records, respectively. Exact sequence-multiset comparison confirmed that applying the reported terminal adaptor trims (354 and 334 bp, respectively) to the local cleaned assemblies reproduced the deposited assemblies without any unexplained differences. See [deposit verification](deposit_verification.md). See [cleaning audit](cleaning_and_polishing_audit.md). Assembly statistics were obtained using QUAST (environment lists 5.3.0); the archived report applies a 500 bp threshold for the main contiguity statistics. BUSCO 6.0.0 assessment used the stramenopiles_odb10 dataset (100 markers). Total lengths include all records. Earlier isolate-matched assemblies and additional public assemblies were assessed for comparison.

## Results and discussion

The deposited Cala2 and Noks1 assemblies contain 346 and 343 sequence records and span 72,287,688 and 72,075,420 bp, respectively. Contiguity was calculated directly from deposited FASTA at a 500 bp cutoff; BUSCO 6.0.0 was repeated on deposited genomes using stramenopiles_odb10 and Miniprot 0.18-r281. At a minimum length of 500 bp, the counts are 346 and 338. N50 increased 27.16-fold and 38.64-fold relative to their respective earlier assemblies. All four assemblies contain 99 complete BUSCO markers. Cala2 changed from 99 single-copy markers to 98 single-copy and one duplicated marker; Noks1 retained 98 single-copy and one duplicated marker. No fragmented markers were detected in these four assemblies. These results demonstrate improved contiguity without a change in total conserved marker recovery. They do not independently establish base accuracy, chromosome completeness or haplotype resolution. Of the 99 complete BUSCO markers, 25 (Cala2) and 24 (Noks1) contain internal stop codons in Miniprot predictions; these require further investigation and should not be treated as verified intact genes.

| Isolate/version | Total bp | All records | Records >=500 bp | N50 >=500 bp | BUSCO C/S/D/F/M (n=100) |
|---|---:|---:|---:|---:|---|
| Cala2 v1 | 70,257,463 | 9,283 | 9,278 | 23,816 | 99/99/0/0/1 |
| Cala2 v2 | 72,287,688 | 346 | 346 | 646,928 | 99/98/1/0/1 |
| Noks1 v1 | 74,456,230 | 12,086 | 12,086 | 19,328 | 99/98/1/0/1 |
| Noks1 v2 | 72,075,420 | 343 | 338 | 746,920 | 99/98/1/0/1 |

Source: [archived baseline metrics](assembly_metrics.tsv) and [deposited v2 metrics](deposited_v2_metrics.tsv). C complete; S single-copy; D duplicated; F fragmented; M missing. GenBank v2 differs from the cleaned sequences solely by the verified terminal adaptor trims; the deposited lengths are given above.

## Associated bacterial genome resources

The Noks1 BioProject lists six bacterial assemblies, labelled complete genomes by NCBI: see [accession table](bacterial_deposits.tsv). All five represented genera (Acidovorax, Methylophilus, Pseudomonas, Sphingobium and Xanthomonas) occur among the enriched taxa in Goossens et al. (2023), Fig. 1f. Three include core HAM ASVs in Fig. 2e. The selected five MAGs in the student study represent a different subset, including Cala2 Hpa-523 and Noks1_721; reconcile local-to-deposit identities and recover the complete Cala2 catalogue. These are metagenome-derived sequences, not cultured isolates. The overlap is at genus level; direct ANI and aligned fraction comparisons with PRJNA1011284 are required to evaluate strain relatedness. No protective effect or physical association with spores is inferred. See [associated bacteria evidence](associated_bacteria.md).

## Limitations and scope

These are draft assemblies rather than demonstrated chromosome-level assemblies. Differences in total assembly length may reflect representation of repeats, haplotypes, or excluded sequences; the causes are not established. Annotation transfer should be described separately once its exact inputs, outputs and validation are documented. Local Liftoff transfer from Ensembl Protists release 63 Emoy2 using -copies yielded 14,041 and 14,100 gene features. Subsequent curated BRAKER4 submission packages exist, but final annotation release and validation remain unresolved. See [annotation evidence](annotation_evidence.md). Associated bacterial genomes are a core resource output. Quantitative mapping results remain provisional pending denominator and provenance checks. Historical heterozygosity is optional.

## Declarations

[Author contributions; funding; conflicts; acknowledgements; AI assistance disclosure if required; data availability. Confirm with all authors. Include page numbers in future formatted drafts.]

## Reference leads

- Baxter et al. (2010), Signatures of adaptation to obligate biotrophy in the Hyaloperonospora arabidopsidis genome. https://pubmed.ncbi.nlm.nih.gov/21148394/
- A Suppressor/Avirulence Gene Combination in Hyaloperonospora arabidopsidis Determines Race Specificity in Arabidopsis thaliana (2018). https://doi.org/10.3389/fpls.2018.00265
- ATR2Cala2 from Arabidopsis-infecting downy mildew requires 4 TIR-NLR immune receptors for full recognition (2024). https://doi.org/10.1111/nph.19790
- Shumate A, Salzberg SL (2021). Liftoff: accurate mapping of gene annotations. Bioinformatics 37:1639–1643. https://doi.org/10.1093/bioinformatics/btaa1016
- Goossens P et al. (2023). Obligate biotroph downy mildew consistently induces near-identical protective microbiomes in Arabidopsis thaliana. Nature Microbiology 8:2349–2364. https://doi.org/10.1038/s41564-023-01502-y
- Add verified software citations and original assembly references in Zotero.
- Journal guidance: https://www.microbiologyresearch.org/article-types and https://www.microbiologyresearch.org/open-data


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

## Co-author review draft v3 prepared — 14 December 2026

Private Word draft Hpa_Access_Microbiology_coauthor_review_v3.docx delivered in chat (nine pages, numbered). It supersedes v2 and includes the verified six non-redundant MAGs, CheckM2 results, ANI/AF figure, four MUMmer comparisons, exact Hpa-346 provenance, Hpa-800 redundancy and pending suppression request. No private Word manuscript uploaded to public repo. Provisional byline David J. Studholme, Tsz Yau Wong, Mahmut Tör follows original Word relative ordering; author order still requires confirmation (earlier repository provisional ordering differs). Co-author review is next; no major new computational analysis required. Resolve sample preparation, sequencing and bacterial assembly/circularisation provenance, annotation release/validation, BUSCO internal stops, primary historical read-mapping evidence, NCBI suppression confirmation, funding/contributions and bibliography before submission. CheckM2, skani and MUMmer references included (doi:10.1038/s41592-023-01940-w; doi:10.1038/s41592-023-02018-3; doi:10.1371/journal.pcbi.1005944). Final journal formatting and Zotero checks remain pending. Figure PNG/SVG available in earlier chat; repository script generates earlier layout.

## Co-author draft v4 — 14 December 2026

Confirmed by David: author order Tsz Yau Wong, Mahmut Tör, David J. Studholme (corresponding author). This supersedes all earlier provisional orders. Private Word v4 delivered in chat, nine numbered pages; specified combined author query removed. Funding statement supplied by David: BB/T010916/1 (BBSRC, NERC, Defra and Scottish Government, Strategic Priorities Fund Bacterial Plant Diseases programme, Xanthomonas plant diseases: mitigating existing, emerging and future threats to UK agriculture). Candidate additional BBSRC grant BB/V014609/1 identified from related publication; applicability to this paper to confirm, because supplied GtR person page was inaccessible. Exeter Sequencing Facility acknowledgement includes MR/M008924/1 (PromethION) and BB/Z515942/1 (NovaSeq X), on basis of existing instrument evidence; verify historical HiSeq facility provenance before adding its equipment awards. Official source https://www.exeter.ac.uk/research/facilities/sequencing/termsandfaqs/. Required institutional Rights Retention statement in Acknowledgements and future cover letter: ‘For the purpose of open access, the author has applied a Creative Commons Attribution (CC BY) licence to any Author Accepted Manuscript version arising from this submission’. Choose CC BY 4.0, check Read & Publish eligibility at submission, retain Data Summary, upload accepted manuscript via Symplectic to ORE upon acceptance (at latest within three months); send published PDF to sequencing facility and add ARC – Isca unclassified label in Symplectic as applicable. These are standing requirements for future manuscripts. Private draft not uploaded to public GitHub.
