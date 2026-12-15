# Cala2 and Noks1 manuscript handover

## Current resume point — co-author review underway (14 December 2026)

**Use this section as the authoritative current status; it supersedes earlier dated plans and provisional manuscript versions below.**

David emailed the same private Word manuscript, `Hpa_Access_Microbiology_coauthor_review_v6.docx`, separately to Tsz Yau Wong and Mahmut Tör on 14 December 2026. Await their responses. Version 6 is the fixed coauthor-circulation baseline for review (official Microbiology Society Other_research_template_2024.docx, 11 numbered pages, four tables and ANI/AF figure). It is available in the prior ChatGPT conversation/file history or from David; do not publish the private draft, student report or correspondence to this public repository. Confirmed byline: Tsz Yau Wong, Mahmut Tör, David J. Studholme (corresponding author). No new Word revision while awaiting replies. David subsequently requested a reproducible MAG read-mapping reassessment (15 December); see the new current analysis below.

### On resumption

1. Obtain both co-authors' comments and the actual circulated v6 Word file (retrieve from file history if available). Revise from the latest author-held v7 (received 15 December) or its successor, not from older versions or the public working text; keep v6 as the coauthor-circulation baseline. Keep official template, automatic section/page numbering, tables, figure and confirmed byline.
2. Explicitly state in the final manuscript that Tsz Yau Wong undertook her work as an undergraduate student research project under David J. Studholme's supervision. Suggested acknowledgement/contribution wording: “Tsz Yau Wong undertook the bacterial genome investigations as part of an undergraduate research project under the supervision of David J. Studholme.” Refine description of her specific analyses with her feedback; do not invent CRediT roles.
3. Incorporate Mahmut's biological material, propagation, spore collection and DNA extraction details, and Tsz Yau's bacterial assembly/read-mapping methodology and interpretation. Confirm affiliations, contributions and declarations with the authors.
4. Funding statement is provisional and expected to need revision. Confirm which project grants actually supported this work, including user-supplied BB/T010916/1 and candidate BB/V014609/1, and instrument-specific sequencing facility awards. Preserve the University of Exeter Rights Retention statement verbatim in acknowledgements and cover letter, CC BY 4.0, and Data Summary. Do not treat the candidate grant as confirmed.
5. **David will manually insert Zotero citations in Word.** Keep clear citation placeholders or author/year/DOI reference leads until then; do not fabricate Zotero field codes or lock in manually numbered citations. Preserve any Zotero fields already inserted during later edits. Verify bibliography and citation ordering after Zotero insertion.
6. Check NCBI response to Hpa-800 suppression request and public release status of Liftoff annotation. BRAKER4 was not submitted and is out of scope. Keep annotation-quality caveats and genome-mode BUSCO internal-stop caveat; resolve remaining methodological questions without expanding scope unnecessarily.
7. Finalise manuscript and prepare covering letter only after review; check journal guidance and Read & Publish eligibility at submission. Retain accepted-manuscript ORE/Symplectic deposit requirement.

Scientific analyses are substantially complete apart from the newly commissioned MAG read recruitment and outstanding ASV comparison. Outstanding issues are author feedback, provenance/metadata, funding, citation insertion, annotation availability and NCBI confirmation. Do not restart completed ANI, CheckM2, MUMmer or assembly analyses absent a specific reason.


Prepared 12 December 2026. [Evidence snapshot](https://github.com/davidjstudholme/hpa-genome-assembly/tree/9149530071ede03ee153674596a324e6534558a9) · [Assembly records](docs/assembly_records.md) · [Bacterial evidence](docs/associated_bacteria.md)

## Resume here

The working format is an *Access Microbiology* Technical Resource. The working title is **Improved genome assemblies of *Hyaloperonospora arabidopsidis* isolates Cala2 and Noks1**. Confirm the target and current author guidance before submission. Start from the latest author-held Word draft. It includes template instructions, a provisional data statement, a software list and several outline headings. Keep private drafts and the student report outside this repository.

**Current next task:** circulate co-author review draft. [Deposited v2 metrics](docs/deposited_v2_metrics.tsv) and exact trim verification are complete. Resolve annotation release status, internal BUSCO stops and sequencing provenance before submission.

## Authors

The author team confirmed by David on 14 December 2026 comprises Mahmut Tor (University of Worcester), Tsz Yau Wong (University of Exeter; middle author), and David J. Studholme (University of Exeter). Confirmed byline: Tsz Yau Wong, Mahmut Tör, David J. Studholme (corresponding author). Confirm affiliations and contributions before submission.

## Evidence for the paper

| Section | Source and defensible claim | Remaining work |
| --- | --- | --- |
| Introduction | The two earlier drafts provide isolate-matched baselines. Emoy2 supplies wider context. | Cite the original assemblies and explain why these two isolates matter. |
| Data availability | [Seven runs](docs/runs.tsv) across two BioProjects. Four Illumina libraries appear in the bacterial comparison. | Confirm public release, BioSample links and actual use of each run. SRR33638550 occurs in retrieval and renaming records. Its downstream role needs confirmation. |
| Methods | [Historical commands](commands.sh), [assessment records](final_assemblies/) and [environments](README.md#start-here). | Recover sample provenance, sequencing details and the recorded reasons for final assembly selection. Match tool versions to run logs. An installed package alone does not prove use. |
| Assembly results | [Paired comparisons](docs/paired_comparisons.tsv) show increased N50 with 99/100 complete markers in each version. | Report the 500 bp cutoff. Cala2 changes from 99 single-copy markers to 98 single-copy and one duplicated. Avoid claiming improved completeness or accuracy from N50. |
| Bacterial observations | Five reported MAGs represent four genera also present in Goossens et al. (2023), Fig. 1f. | Resolve the reporting issues below and agree attribution before including student-derived results. |
| Author statements | The draft declarations are incomplete. | Confirm contributions, acknowledgements, funding, conflicts, data availability and figure permissions with contributors. |

## Proposed tables and figure

1. **Table 1.** Isolate, BioProject, BioSample, run, technology and role. Distinguish the historical read sets from the later sequencing. Do not assume every downloaded run contributed to the final assemblies.
2. **Table 2.** Present each v1 beside its cleaned counterpart. Include total length, record counts, N50 and BUSCO categories with denominators. Keep the [nine-assembly table](docs/assembly_metrics.tsv) as supplementary material.
3. **Optional figure.** A paired plot of N50 with one pair per isolate would illustrate the main result. Omit it if Table 2 communicates the comparison clearly. The Mash plots concern alternative assemblies and answer a different question.

## Bacterial evidence and limits

The report's Table 2 and conclusion support a stronger Noks1_721 mapping signal in Noks1. A discussion sentence instead names Cala2. Preserve the [four reported values](docs/associated_bacteria.md) and check the primary summaries before quoting them. The older Cala2 result is printed as 0.01% but classified as negative. Do not translate that classification into absolute absence.

The report's totals equal sums of five per-MAG percentages. Unique read assignment has not been established, particularly for the two *Methylophilus* entries. Do not describe those sums as the fraction of bacterial DNA. Library age and sequencing platform vary together. Neither a temporal trend nor persistent colonisation follows from the comparison.

The published study concerns Cala2 and **Noco2** in its main experiment. This project concerns Cala2 and **Noks1**. A genus in common does not establish matching ASVs, strain identity or protection. If primary evidence remains unavailable, restrict the discussion to qualitative context and omit quantitative microbiome claims. The assembly comparison stands independently.

## Heterozygosity

[Historical figures and reanalysis](heterozygosity/README.md) · [Window counts](heterozygosity/windows.tsv)

**Research question.** Does the apparent contrast between Cala2 and Noks persist when the comparison accounts for depth, callable sequence and reference choice? The historical window ranking changes with the denominator. Treat this as a reason to investigate, without assuming the isolates differ in genome-wide heterozygosity.

1. **Resolve provenance.** Look for the original reference manifest, scaffold renaming key, library identifiers, pileup bin definitions and original analysis notes. Verify Noks versus Noks1. Keep Waco9 separate unless corresponding data are recovered. Check the [run register](docs/runs.tsv) without inferring historical identities from dates.
2. **Separate two comparisons.** A historical replication needs the original coordinate system. A contemporary comparison needs documented versioned assemblies and matched library provenance. Distinguish the effect of changing the reference while holding reads fixed from that of changing the library while holding the reference fixed. Do not equate scaffolds by number.
3. **Define the endpoint.** For a modern estimate report heterozygous sites per callable base with numerator and denominator for each isolate. Distinguish missing data from homozygosity. Address unequal depth, ambiguous mapping, repeats and representation of alternative haplotypes. Report the effect of restricting comparisons to shared callable sequence. Overlapping windows are descriptive, not independent replicates.
4. **Decide manuscript scope.** A supplementary figure could pair regional heterozygosity with coverage and callable fraction if the result is robust. Otherwise retain the historical work as context and keep the assembly paper focused on contiguity. Do not infer loss of heterozygosity, ploidy or temporal change from these plots alone.

## Recheck the evidence

From the repository root, the following read-only checks compare the summaries against their recorded inputs. Run each separately. Expect no differences.

```bash
python3 scripts/summarise_archive.py | diff -u docs/assembly_metrics.tsv -
python3 scripts/paired_comparisons.py | diff -u docs/paired_comparisons.tsv -
```

The first check uses archived reports. The second calculates ratios from the summary table. Neither verifies a remote deposit. Preserve the commit identifier, retrieval dates and source versions when updating the manuscript tables. Do not execute the historical command archive as a batch.

## Revised manuscript scope (14 December 2026)

Associated bacterial genomes are now a core resource, not an optional extension. See [bacterial deposits](docs/bacterial_deposits.tsv) and [associated bacteria](docs/associated_bacteria.md). Complete Cala2 inventory and reconcile Noks1_721 versus Hpa-346 before asserting identity. Compare against Goossens et al. PRJNA1011284 using ANI and aligned fraction; retain caveats about mapping denominators and biological function.

## HAM comparison progress — 14 December 2026

[Run instructions and resume point](docs/ham_comparison_workflow.md). Noks1 screenshot catalogue committed; five named entries independently corroborated by indexed NCBI project page. Cala2 and comparator inventory pending local download. Scripts run_ham_comparison.sh and catalogue_ham_genomes.py committed but not yet executed against real genomes. Next: run workflow, review catalogue and ANI/AF, reconcile Hpa-346 vs Noks1_721, then assess MAG quality and recover mapping evidence. No new ANI values yet. See also 2026 follow-up doi:10.1093/ismejo/wrag016.

## Successful first ANI run — 14 December 2026

NCBI Datasets 18.42.0 and skani 0.4.0 (learned ANI mode). Downloads returned 3, 12 and 62 records for PRJNA297499, PRJNA298674 and PRJNA1011284 respectively, including paired GenBank/RefSeq records. Retaining GCA only gives seven query bacterial assemblies (one Cala2, six Noks1) and 31 comparator assemblies. The 15 reported GCA-to-GCA comparisons are archived in [ham_ani_genbank.tsv](docs/ham_ani_genbank.tsv). Hpa-346 matches all 13 Xanthomonas references (12 at 100.00% estimated ANI, one at 99.99%; AF reference 100%, AF query 96.57–99.91%). Hpa-799 vs WCS2017Hpa-17: 99.99% ANI, AF reference/query 98.09/97.88%. Hpa-800 vs same reference: 99.92% ANI, AF 26.41/98.82%; 1.392 Mb query may be incomplete or redundant with Hpa-799; investigate before counting independent genomes. No other GCA comparisons reported, not evidence of absence or zero ANI. No Methylophilus or Pseudomonas reference genomes in this comparator project. Acidovorax references present but no reported match. skani rounded estimated ANI is not proof of zero SNPs.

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

## Annotation scope confirmed by David — 14 December 2026

BRAKER4 work was not submitted to NCBI and is excluded from the manuscript. Describe only Liftoff transfer from Emoy2 (Ensembl Protists release 63; -copies) and local gene-feature counts (14,041 Cala2, 14,100 Noks1). Do not claim public annotation release until verified. Treat gene models as provisional: reference transfer may miss divergent or isolate-specific genes, propagate reference annotation errors, and some transferred models have invalid ORFs. Genome-mode BUSCO internal stops warrant caution but do not directly assess Liftoff models. Private Word v6 uses the official Microbiology Society template with page numbering, revised annotation limitations, and no BRAKER4 author query. No new annotation work required before co-author circulation.

## Targeted Acidovorax comparison — 15 December 2026

The previously unreported Hpa-609 comparisons have now been resolved by David's local skani dist run using the existing GenBank packages and seven Acidovorax comparator genomes from PRJNA1011284 (selected by catalogue organism name; five WCS2018Noco2 isolates and two WCS2018Cala2 isolates). Command: `skani dist --rl ham_workdir/acidovorax_refs.list --ql ham_workdir/hpa609.list --slow -s 70 --min-af 5 -t 8 -o ham_workdir/acidovorax_ani_sensitive.tsv`. Hpa-609 (GCA_056989755.1) returned ANI 82.19–82.36%, aligned fraction of references 33.56–34.26%, and aligned fraction of Hpa-609 23.99–24.37%; all seven values archived in [sensitive ANI results](docs/ham_acidovorax_ani_sensitive.tsv). Results are separately archived from the default-parameter comparison. The low ANI and limited alignment strongly support a divergent lineage, not the same species as the cultured comparator genomes. Do not attribute the prior missing result to a particular skani filter without testing. The sensitive-mode ANI is estimated over aligned regions, not whole-genome identity. Hpa-609 affiliation to ASV a4065 is unresolved; next compare all full-length 16S rRNA copies and the exact published ASV sequence (or the matching amplicon region, explicitly distinguishing these approaches). Consider taxonomic placement against type/reference genomes and independent alignment if warranted. Update manuscript Methods, Results and ANI/AF figure with clearly marked sensitive-mode results at next revision; preserve circulated v6.

Manuscript status: David circulated private v6 to Tsz Yau Wong and Mahmut Tör on 14 December; awaiting their replies. Final manuscript should state that Tsz Yau completed work as an undergraduate project under David's supervision, revisit funding acknowledgements, and allow David to insert Zotero citations manually. This new comparison is for the next revision, not a replacement of the circulated draft.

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

David ran scripts/compare_acidovorax_16s.py successfully in hpa-rrna. Barrnap predicted three 1,525-bp 16S copies in Hpa-609 and one 1,529-bp copy in each of seven draft comparator assemblies (predicted assembly counts, not proof of biological copy number in the cultured isolates). All 21 reported Hpa-609-to-reference BLASTN alignments covered 100% of both predicted sequences, with 97.384% identity, 1,529 alignment columns, 36 mismatches and one gap opening (four gap columns inferred from lengths). Identical alignment statistics do not prove the three query copies or seven reference copies are individually sequence-identical; compare FASTA strings if needed. Results archived in [copy counts](docs/ham_acidovorax_16s_copies.tsv) and [BLAST table](docs/ham_acidovorax_16s_blast.tsv). Confirm software versions from ham_workdir/acidovorax_16s/versions.txt. Full-length 16S divergence is consistent with ANI 82.19–82.36%; it does not establish whether the shorter Goossens a4065 ASV sequence is identical. Their 2023 article cites Zenodo doi:10.5281/zenodo.8307753 for code and postprocessed amplicon data; the archive could not be opened via web search. Inspect its files from the server (Zenodo API https://zenodo.org/api/records/8307753), verify exact ASV-to-sequence mapping and run script with --asv once available. If unavailable, compare amplicon region using documented primer sequences and label that result an inferred region comparison, not exact ASV identity. Preserve v6, incorporate verified new results in next revision.

## 16S software and published archive provenance — 15 December 2026

David confirmed barrnap 0.9 and BLASTN 2.17.0+ (package build 22 August 2026) from versions.txt. Zenodo API metadata for record 8307753 was successfully retrieved on the server as ham_workdir/goossens_zenodo.json. It identifies the authors' repository [pimgoossens/Hpa_associated_microbiomes](https://github.com/pimgoossens/Hpa_associated_microbiomes) and the archived file `pimgoossens/Hpa_associated_microbiomes-Goossens_Spooren_Hpa-associated_microbiomes_2023-09-01.zip` (100,471,291 bytes). Repository README accessible but GitHub code search returned no ASV hits. Next download the versioned archive via the API metadata files[0].links.self and inspect its filenames/ASV metadata; a4065 sequence still unverified. Keep the large archive in ham_workdir, not in Git. No manuscript changes yet.

## Exact published Acidovorax ASV sequence recovered — 15 December 2026

The Zenodo archive extracted listing confirms GitHub revision ca54987. Using the original repository at that revision, Figure_1/Data/ASV_list_core_Hpa_enriched_Tax2.txt identifies a40651859fbc083e4c97aaf60b733a63 as an enriched Acidovorax ASV. The exact 427-nt representative sequence is identical in Figure_1/Data/Exp1_ASV_table_min107_rep_seqs.fasta and Figure_6/Data/runsMerged_SBL_JellePim_16S_trimmed_rep_seqs_NoNonsense_min5Sample_min246CountPerASV.fasta at that revision. Archived as [goossens_asv_a4065.fna](docs/goossens_asv_a4065.fna) with source attribution: Goossens et al., doi:10.1038/s41564-023-01502-y, Zenodo doi:10.5281/zenodo.8307753, https://github.com/pimgoossens/Hpa_associated_microbiomes/tree/ca54987. Next run `python scripts/compare_acidovorax_16s.py --threads 8 --asv docs/goossens_asv_a4065.fna` in hpa-rrna and inspect `ham_workdir/acidovorax_16s/asv_vs_16s.tsv` for 100% ASV coverage, identity, mismatches and gaps across all predicted copies. Exact ASV match status remains pending. Preserve v6.

## MAG read recruitment reassessment requested — 15 December 2026

David requests repeating the student project read-mapping analysis against all six non-redundant deposited MAGs for each Illumina and ONT dataset, with reproducible results for the next manuscript revision. [Workflow and commands](docs/ham_read_mapping_workflow.md); script scripts/map_ham_reads.py. Analyse all seven registered SRA runs separately (five Illumina, two ONT, including SRR33638550). Start with inventory of exact raw FASTQ files; historic commands removed raw ONT files after filtering, so re-retrieval may be needed. Avoid silently using trimmed/filtered inputs. Competitive alignment against six MAGs plus both deposited Hpa genomes as decoys using minimap2 sr/map-ont; validated input and reference provenance, all read/base denominators, primary recruitment, conservative MAPQ/identity/query-coverage filtered read and base fractions and breadth/depth. Do not infer species abundance or absence; inspect genome breadth, ambiguous mapping, platform differences and nonindependence of assembly-source reads. The script has passed syntax, filters, reference/inventory fixture tests but not real mapping integration. Next: David runs the inventory, resolves missing inputs, pilots one Illumina and one ONT run, then all runs; archive 42 vetted MAG-by-run rows and QC/versions and add manuscript figure/table. Keep student contribution and historical results distinct; no edits to circulated v6 yet. ASV a4065 direct comparison remains pending unless David supplies its output.

## Private v7 received and reviewed — 15 December 2026

David supplied Hpa_Access_Microbiology_v7.docx as the latest working draft while mapping runs. Preserve v6 as circulated baseline, but use private v7 or its successor for future revisions. V7 includes live Zotero citation/bibliography fields; preserve these fields and let David refresh citations. Review checklist: replace obsolete duplicate manual bibliography with the Zotero-generated list; verify original 2016 Illumina instrument from primary run metadata (NovaSeq launched in 2017); check isolate-provenance citations; correct MAG BioSample identifiers to each table row; verify sequencing/assembly and MAG extraction/circularisation methods with primary records; include sensitive Acidovorax ANI parameters and both aligned fractions, full-length 16S and pending exact ASV comparison, and the forthcoming per-run competitive mapping results; qualify claims of stable association and MIMAG status until supporting evidence complete; preserve undergraduate-project attribution, funding review and OA statement. No private manuscript uploaded to GitHub; no changes made to v7. Page count/layout will change upon removing duplicate references and incorporating mapping figure.
