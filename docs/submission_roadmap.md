# Submission roadmap — Access Microbiology

## Current resume point — co-author review underway (14 December 2026)

**Use this section as the authoritative current status; it supersedes earlier dated plans and provisional manuscript versions below.**

David emailed the same private Word manuscript, `Hpa_Access_Microbiology_coauthor_review_v6.docx`, separately to Tsz Yau Wong and Mahmut Tör on 14 December 2026. Await their responses. Version 6 is the fixed baseline for review (official Microbiology Society Other_research_template_2024.docx, 11 numbered pages, four tables and ANI/AF figure). It is available in the prior ChatGPT conversation/file history or from David; do not publish the private draft, student report or correspondence to this public repository. Confirmed byline: Tsz Yau Wong, Mahmut Tör, David J. Studholme (corresponding author). No new manuscript revision or computational analysis requested while awaiting replies.

### On resumption

1. Obtain both co-authors' comments and the actual circulated v6 Word file (retrieve from file history if available). Revise from v6, not from older versions or the public working text. Keep official template, automatic section/page numbering, tables, figure and confirmed byline.
2. Explicitly state in the final manuscript that Tsz Yau Wong undertook her work as an undergraduate student research project under David J. Studholme's supervision. Suggested acknowledgement/contribution wording: “Tsz Yau Wong undertook the bacterial genome investigations as part of an undergraduate research project under the supervision of David J. Studholme.” Refine description of her specific analyses with her feedback; do not invent CRediT roles.
3. Incorporate Mahmut's biological material, propagation, spore collection and DNA extraction details, and Tsz Yau's bacterial assembly/read-mapping methodology and interpretation. Confirm affiliations, contributions and declarations with the authors.
4. Funding statement is provisional and expected to need revision. Confirm which project grants actually supported this work, including user-supplied BB/T010916/1 and candidate BB/V014609/1, and instrument-specific sequencing facility awards. Preserve the University of Exeter Rights Retention statement verbatim in acknowledgements and cover letter, CC BY 4.0, and Data Summary. Do not treat the candidate grant as confirmed.
5. **David will manually insert Zotero citations in Word.** Keep clear citation placeholders or author/year/DOI reference leads until then; do not fabricate Zotero field codes or lock in manually numbered citations. Preserve any Zotero fields already inserted during later edits. Verify bibliography and citation ordering after Zotero insertion.
6. Check NCBI response to Hpa-800 suppression request and public release status of Liftoff annotation. BRAKER4 was not submitted and is out of scope. Keep annotation-quality caveats and genome-mode BUSCO internal-stop caveat; resolve remaining methodological questions without expanding scope unnecessarily.
7. Finalise manuscript and prepare covering letter only after review; check journal guidance and Read & Publish eligibility at submission. Retain accepted-manuscript ORE/Symplectic deposit requirement.

Scientific analyses are substantially complete. Outstanding issues are author feedback, provenance/metadata, funding, citation insertion, annotation availability and NCBI confirmation. Do not restart completed ANI, CheckM2, MUMmer or assembly analyses absent a specific reason.


Updated 14 December 2026. See [working text](manuscript_working_text.md) and [research handover](../RESEARCH_HANDOVER.md). The core paper is a Technical Resource describing improved oomycete assemblies and associated bacterial genomes. Keep private drafts and unpublished student reports outside this public repository.

## Author team

The author team confirmed by David on 14 December 2026 comprises Mahmut Tor (University of Worcester), Tsz Yau Wong (University of Exeter; middle author), and David J. Studholme (University of Exeter). Confirmed byline: Tsz Yau Wong, Mahmut Tör, David J. Studholme (corresponding author). Confirm affiliations and contributions before submission.

## P0 — essential before submission

- [x] Verify both GenBank v2 assemblies: exact match after applying documented NCBI terminal adaptor trims. See [verification results](deposit_verification.md).
- [x] Recalculate deposited v2 contiguity directly from FASTA at 500 bp cutoff; repeat BUSCO 6.0.0 with stramenopiles_odb10. [Results](deposited_v2_metrics.tsv). QUAST report was absent; direct FASTA statistics replace it. Investigate internal stops (25/24 complete markers).
- [ ] Confirm Cala2 BioSample, all seven run records, technologies, library relationships and public availability. Distinguish input reads from historical comparisons and unused downloads.
- [ ] Recover isolate provenance, propagation, DNA extraction, library preparation, instrument/basecalling details and actual run yields. Resolve the duplicated facility Nanopore summary and sample pooling using primary records; see [facility QC](../exeter-11671/README.md).
- [ ] Document assembly selection rationale and exact executed software versions. Distinguish Flye assemblies from Trycycler subsampling.
- [x] Reconcile archived cleaning lists and deposited sequences; see [cleaning audit](cleaning_and_polishing_audit.md). Do not claim absence of contamination.
- [x] Record the three-person author team and confirmed middle author.
- [ ] Confirm final byline, corresponding author, affiliations, contributions, funding, acknowledgements and AI disclosure; merge verified working text into the private Word draft. Add page numbers to formatted drafts.
- [ ] Confirm the journal template and data policy at submission: https://www.microbiologyresearch.org/prepare-an-article and https://www.microbiologyresearch.org/open-data.

## Deposit verification (local server)

From the repository root, using NCBI Datasets CLI and Python 3, run each command separately and stop if it fails. Use a new directory if the indicated output already exists.

```bash
mkdir -p deposit_check
datasets download genome accession GCA_001414265.2 GCA_001414525.2 --include genome --filename deposit_check/genomes.zip
unzip deposit_check/genomes.zip -d deposit_check
python3 scripts/verify_deposited_assemblies.py final_assemblies/Cala2.assembly.cleaned.fasta.gz deposit_check/ncbi_dataset/data/GCA_001414265.2/*_genomic.fna
python3 scripts/verify_deposited_assemblies.py final_assemblies/Noks1.assembly.cleaned.fasta.gz deposit_check/ncbi_dataset/data/GCA_001414525.2/*_genomic.fna
```

The helper compares SHA-256 fingerprints of full uppercase sequences, including multiplicity; record ordering and identifiers are ignored, but orientation and sequence edits are not. Exit 0 means identical sequence multisets, exit 1 means mismatch. If different, inspect unmatched sequences and repeat QUAST/BUSCO on the deposited versions with matched settings. Save the text output, retrieval date and accession versions; do not commit the downloaded genome archive or duplicate FASTAs. Both comparisons have been run; the subsequent [exact trim verification](deposit_verification.md) passed for both isolates.

## P1 — strengthen the resource

- [ ] Quantify improvements in contiguity using the existing paired table and confirm report provenance. Consider read mapping and independent k-mer-based assessment of completeness/consensus accuracy if suitable reads are available. Report limitations and avoid conflating BUSCO with sequence accuracy.
- [ ] Recover annotation-transfer records (reference annotation version, exact assembly inputs, software versions and parameters, mapped/unmapped/duplicated feature counts and submission validation). Distinguish transferred gene models from de novo predictions. Verify final annotation corresponds to deposited assembly.
- [ ] Prepare main table of isolate and library metadata; main table of assembly metrics; supplementary nine-assembly comparison. Add a figure only if it contributes beyond the table.
- [ ] Complete software and biological references in Zotero; cite the 2010 Emoy2 genome and 2018/2024 genetic studies using these isolates.

## Associated bacteria — core resource

- [ ] Complete both BioProject bacterial accession inventories, reconcile local contig and deposit labels, recover assembly/circularisation and quality assessment records.
- [ ] Compare deposited MAGs to Goossens et al. reference genomes (PRJNA1011284) using ANI and aligned fraction; distinguish genus overlap from strain identity.
- [ ] Recover student mapping evidence and denominators; include a provisional or verified read-mapping table as appropriate.

## P2 — optional scope, not submission blockers

- Historical heterozygosity: retain existing archive and methodological caveats. A new analysis is not required for an assembly-focused paper; avoid making unsupported ploidy or temporal claims.
- Broader comparative genomics: reserve substantial new biological analyses for later work unless they answer a specific resource-validation question.

## Next handover

Deposit verification is complete. Deposited v2 metrics and BUSCO are complete. Circulate review draft; resolve annotation and sequencing provenance before submission. Do not rerun the historical commands.sh wholesale.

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

## Co-author review draft v3 prepared — 14 December 2026

Private Word draft Hpa_Access_Microbiology_coauthor_review_v3.docx delivered in chat (nine pages, numbered). It supersedes v2 and includes the verified six non-redundant MAGs, CheckM2 results, ANI/AF figure, four MUMmer comparisons, exact Hpa-346 provenance, Hpa-800 redundancy and pending suppression request. No private Word manuscript uploaded to public repo. Provisional byline David J. Studholme, Tsz Yau Wong, Mahmut Tör follows original Word relative ordering; author order still requires confirmation (earlier repository provisional ordering differs). Co-author review is next; no major new computational analysis required. Resolve sample preparation, sequencing and bacterial assembly/circularisation provenance, annotation release/validation, BUSCO internal stops, primary historical read-mapping evidence, NCBI suppression confirmation, funding/contributions and bibliography before submission. CheckM2, skani and MUMmer references included (doi:10.1038/s41592-023-01940-w; doi:10.1038/s41592-023-02018-3; doi:10.1371/journal.pcbi.1005944). Final journal formatting and Zotero checks remain pending. Figure PNG/SVG available in earlier chat; repository script generates earlier layout.

## Co-author draft v4 — 14 December 2026

Confirmed by David: author order Tsz Yau Wong, Mahmut Tör, David J. Studholme (corresponding author). This supersedes all earlier provisional orders. Private Word v4 delivered in chat, nine numbered pages; specified combined author query removed. Funding statement supplied by David: BB/T010916/1 (BBSRC, NERC, Defra and Scottish Government, Strategic Priorities Fund Bacterial Plant Diseases programme, Xanthomonas plant diseases: mitigating existing, emerging and future threats to UK agriculture). Candidate additional BBSRC grant BB/V014609/1 identified from related publication; applicability to this paper to confirm, because supplied GtR person page was inaccessible. Exeter Sequencing Facility acknowledgement includes MR/M008924/1 (PromethION) and BB/Z515942/1 (NovaSeq X), on basis of existing instrument evidence; verify historical HiSeq facility provenance before adding its equipment awards. Official source https://www.exeter.ac.uk/research/facilities/sequencing/termsandfaqs/. Required institutional Rights Retention statement in Acknowledgements and future cover letter: ‘For the purpose of open access, the author has applied a Creative Commons Attribution (CC BY) licence to any Author Accepted Manuscript version arising from this submission’. Choose CC BY 4.0, check Read & Publish eligibility at submission, retain Data Summary, upload accepted manuscript via Symplectic to ORE upon acceptance (at latest within three months); send published PDF to sequencing facility and add ARC – Isca unclassified label in Symplectic as applicable. These are standing requirements for future manuscripts. Private draft not uploaded to public GitHub.

## Annotation scope confirmed by David — 14 December 2026

BRAKER4 work was not submitted to NCBI and is excluded from the manuscript. Describe only Liftoff transfer from Emoy2 (Ensembl Protists release 63; -copies) and local gene-feature counts (14,041 Cala2, 14,100 Noks1). Do not claim public annotation release until verified. Treat gene models as provisional: reference transfer may miss divergent or isolate-specific genes, propagate reference annotation errors, and some transferred models have invalid ORFs. Genome-mode BUSCO internal stops warrant caution but do not directly assess Liftoff models. Private Word v6 uses the official Microbiology Society template with page numbering, revised annotation limitations, and no BRAKER4 author query. No new annotation work required before co-author circulation.

## Targeted Acidovorax comparison — 15 December 2026

The previously unreported Hpa-609 comparisons have now been resolved by David's local skani dist run using the existing GenBank packages and seven Acidovorax comparator genomes from PRJNA1011284 (selected by catalogue organism name; five WCS2018Noco2 isolates and two WCS2018Cala2 isolates). Command: `skani dist --rl ham_workdir/acidovorax_refs.list --ql ham_workdir/hpa609.list --slow -s 70 --min-af 5 -t 8 -o ham_workdir/acidovorax_ani_sensitive.tsv`. Hpa-609 (GCA_056989755.1) returned ANI 82.19–82.36%, aligned fraction of references 33.56–34.26%, and aligned fraction of Hpa-609 23.99–24.37%; all seven values archived in [sensitive ANI results](ham_acidovorax_ani_sensitive.tsv). Results are separately archived from the default-parameter comparison. The low ANI and limited alignment strongly support a divergent lineage, not the same species as the cultured comparator genomes. Do not attribute the prior missing result to a particular skani filter without testing. The sensitive-mode ANI is estimated over aligned regions, not whole-genome identity. Hpa-609 affiliation to ASV a4065 is unresolved; next compare all full-length 16S rRNA copies and the exact published ASV sequence (or the matching amplicon region, explicitly distinguishing these approaches). Consider taxonomic placement against type/reference genomes and independent alignment if warranted. Update manuscript Methods, Results and ANI/AF figure with clearly marked sensitive-mode results at next revision; preserve circulated v6.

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

David ran scripts/compare_acidovorax_16s.py successfully in hpa-rrna. Barrnap predicted three 1,525-bp 16S copies in Hpa-609 and one 1,529-bp copy in each of seven draft comparator assemblies (predicted assembly counts, not proof of biological copy number in the cultured isolates). All 21 reported Hpa-609-to-reference BLASTN alignments covered 100% of both predicted sequences, with 97.384% identity, 1,529 alignment columns, 36 mismatches and one gap opening (four gap columns inferred from lengths). Identical alignment statistics do not prove the three query copies or seven reference copies are individually sequence-identical; compare FASTA strings if needed. Results archived in [copy counts](ham_acidovorax_16s_copies.tsv) and [BLAST table](ham_acidovorax_16s_blast.tsv). Confirm software versions from ham_workdir/acidovorax_16s/versions.txt. Full-length 16S divergence is consistent with ANI 82.19–82.36%; it does not establish whether the shorter Goossens a4065 ASV sequence is identical. Their 2023 article cites Zenodo doi:10.5281/zenodo.8307753 for code and postprocessed amplicon data; the archive could not be opened via web search. Inspect its files from the server (Zenodo API https://zenodo.org/api/records/8307753), verify exact ASV-to-sequence mapping and run script with --asv once available. If unavailable, compare amplicon region using documented primer sequences and label that result an inferred region comparison, not exact ASV identity. Preserve v6, incorporate verified new results in next revision.

## 16S software and published archive provenance — 15 December 2026

David confirmed barrnap 0.9 and BLASTN 2.17.0+ (package build 22 August 2026) from versions.txt. Zenodo API metadata for record 8307753 was successfully retrieved on the server as ham_workdir/goossens_zenodo.json. It identifies the authors' repository [pimgoossens/Hpa_associated_microbiomes](https://github.com/pimgoossens/Hpa_associated_microbiomes) and the archived file `pimgoossens/Hpa_associated_microbiomes-Goossens_Spooren_Hpa-associated_microbiomes_2023-09-01.zip` (100,471,291 bytes). Repository README accessible but GitHub code search returned no ASV hits. Next download the versioned archive via the API metadata files[0].links.self and inspect its filenames/ASV metadata; a4065 sequence still unverified. Keep the large archive in ham_workdir, not in Git. No manuscript changes yet.

## Exact published Acidovorax ASV sequence recovered — 15 December 2026

The Zenodo archive extracted listing confirms GitHub revision ca54987. Using the original repository at that revision, Figure_1/Data/ASV_list_core_Hpa_enriched_Tax2.txt identifies a40651859fbc083e4c97aaf60b733a63 as an enriched Acidovorax ASV. The exact 427-nt representative sequence is identical in Figure_1/Data/Exp1_ASV_table_min107_rep_seqs.fasta and Figure_6/Data/runsMerged_SBL_JellePim_16S_trimmed_rep_seqs_NoNonsense_min5Sample_min246CountPerASV.fasta at that revision. Archived as [goossens_asv_a4065.fna](goossens_asv_a4065.fna) with source attribution: Goossens et al., doi:10.1038/s41564-023-01502-y, Zenodo doi:10.5281/zenodo.8307753, https://github.com/pimgoossens/Hpa_associated_microbiomes/tree/ca54987. Next run `python scripts/compare_acidovorax_16s.py --threads 8 --asv docs/goossens_asv_a4065.fna` in hpa-rrna and inspect `ham_workdir/acidovorax_16s/asv_vs_16s.tsv` for 100% ASV coverage, identity, mismatches and gaps across all predicted copies. Exact ASV match status remains pending. Preserve v6.

## MAG read recruitment reassessment requested — 15 December 2026

David requests repeating the student project read-mapping analysis against all six non-redundant deposited MAGs for each Illumina and ONT dataset, with reproducible results for the next manuscript revision. [Workflow and commands](ham_read_mapping_workflow.md); script scripts/map_ham_reads.py. Analyse all seven registered SRA runs separately (five Illumina, two ONT, including SRR33638550). Start with inventory of exact raw FASTQ files; historic commands removed raw ONT files after filtering, so re-retrieval may be needed. Avoid silently using trimmed/filtered inputs. Competitive alignment against six MAGs plus both deposited Hpa genomes as decoys using minimap2 sr/map-ont; validated input and reference provenance, all read/base denominators, primary recruitment, conservative MAPQ/identity/query-coverage filtered read and base fractions and breadth/depth. Do not infer species abundance or absence; inspect genome breadth, ambiguous mapping, platform differences and nonindependence of assembly-source reads. The script has passed syntax, filters, reference/inventory fixture tests but not real mapping integration. Next: David runs the inventory, resolves missing inputs, pilots one Illumina and one ONT run, then all runs; archive 42 vetted MAG-by-run rows and QC/versions and add manuscript figure/table. Keep student contribution and historical results distinct; no edits to circulated v6 yet. ASV a4065 direct comparison remains pending unless David supplies its output.

## Private v7 received and reviewed — 15 December 2026

David supplied Hpa_Access_Microbiology_v7.docx as the latest working draft while mapping runs. Preserve v6 as circulated baseline, but use private v7 or its successor for future revisions. V7 includes live Zotero citation/bibliography fields; preserve these fields and let David refresh citations. Review checklist: replace obsolete duplicate manual bibliography with the Zotero-generated list; verify original 2016 Illumina instrument from primary run metadata (NovaSeq launched in 2017); check isolate-provenance citations; correct MAG BioSample identifiers to each table row; verify sequencing/assembly and MAG extraction/circularisation methods with primary records; include sensitive Acidovorax ANI parameters and both aligned fractions, full-length 16S and pending exact ASV comparison, and the forthcoming per-run competitive mapping results; qualify claims of stable association and MIMAG status until supporting evidence complete; preserve undergraduate-project attribution, funding review and OA statement. No private manuscript uploaded to GitHub; no changes made to v7. Page count/layout will change upon removing duplicate references and incorporating mapping figure.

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

### FTP pilot resumed successfully — 15 December 2026

David reports the previously stalled SRR3254743 mate 1 completed after automatic resume and passed ENA MD5 f067c078f0028ca1c2d58f2c2a4f41eb. Mate 2 was 43% downloaded at ~11.4 MiB/s average when he reported progress. Both mates must verify before mapping is attempted; mapping is chained with &&. No completed mapping results yet. Let current job finish, then inspect ham_workdir/mapping/run_qc.tsv and mag_metrics.tsv. Do not restart active transfer or launch competing downloads unnecessarily.

### First pilot FASTQs both verified; mapping started — 15 December 2026

David reports ENA FTP completed SRR3254743 mate 2 and verified MD5 0ee2b04febb9deb0c6c856758f4da22c; mate 1 had already verified. Subsequent transient HTTP 504/500 during ENA metadata requests did not prevent manifest creation or pilot mapper startup. SeqKit processed both FASTQs successfully. Script then hashes the input files and streams minimap2 alignment records, with stderr to ham_workdir/mapping/SRR3254743/minimap2.log; silent terminal is expected. Monitor `tail -f ham_workdir/mapping/SRR3254743/minimap2.log` in a separate terminal, inspect process CPU activity. Do not interrupt a running successful pilot solely for silence. Added stage and every-five-million-primary-read progress messages for future runs (fd24ca4, syntax checked, metrics unchanged). Pull only after current job finishes. No mapping result yet supplied.
