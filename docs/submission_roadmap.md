# Submission roadmap — Access Microbiology

Updated 14 December 2026. See [working text](manuscript_working_text.md) and [research handover](../RESEARCH_HANDOVER.md). The core paper is a Technical Resource describing improved oomycete assemblies and associated bacterial genomes. Keep private drafts and unpublished student reports outside this public repository.

## Author team

The author team confirmed by David on 14 December 2026 comprises Mahmut Tor (University of Worcester), Tsz Yau Wong (University of Exeter; middle author), and David J. Studholme (University of Exeter). Provisional byline: Mahmut Tor, Tsz Yau Wong, David J. Studholme; confirm first/last-author order, corresponding author, exact affiliations and CRediT contributions before submission.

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
