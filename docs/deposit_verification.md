# Deposited assembly verification

## GenBank confirmed removal of redundant Hpa-800 — 17 December 2026

GenBank submission staff confirmed to David that WGS genome JBXRSE000000000 (Hpa-800; SUB15470974, PRJNA298674, SAMN50023514; associated assembly GCA_056989815.1 and chromosome CM168030.1) has been removed from GenBank and collaborator distribution at his request. GenBank stated it will no longer be in its BLAST databases, Entrez indexing or release distributions, but may remain retrievable by accession and in third-party databases. The response explicitly names the WGS accession; individual live Assembly, nucleotide and BioSample record statuses have not independently been verified. Hpa-799 (GCA_056989775.1; chromosome 2 CM168028.1) remains the intended retained two-chromosome genome. Exact sequence comparison previously established that CM168030.1 duplicated CM168028.1 (1,392,249 bp); the six non-redundant MAG analyses already excluded Hpa-800, so no recalculation is required. Keep historical comparison outputs and provenance; do not count the suppressed genome as a separate resource. Notify GenBank when any paper citing the sequence/accession is published, as requested. The submitted manuscript is unchanged; update wording at revision to reflect confirmed removal rather than a pending request, if necessary. This supersedes dated pending-status notes below. Source: author-reported GenBank correspondence; private correspondence not deposited here.

User-run NCBI Datasets download and sequence-multiset comparison, reported 14 December 2026. Both accession-version downloads succeeded and package validation passed (6/6 files).

| Metric | Cala2 GCA_001414265.2 | Noks1 GCA_001414525.2 |
|---|---:|---:|
| Cleaned records | 346 | 343 |
| Deposited records | 346 | 343 |
| Cleaned bases | 72288042 | 72075754 |
| Deposited bases | 72287688 | 72075420 |
| Cleaned-only records | 11 | 10 |
| Cleaned-only bases | 1523954 | 3435481 |
| Deposited-only records | 11 | 10 |
| Deposited-only bases | 1523600 | 3435147 |
| Net bases removed | 354 | 334 |
| Exact sequence multiset match | false | false |

The number of changed records and net length differences agree exactly with the terminal adaptor-trimming instructions in the [archived NCBI reports](cleaning_and_polishing_audit.md). The subsequent exact sequence comparison below confirms that the specified terminal trims are the sole sequence differences (ignoring identifiers and record order).

## Confirm exact sequence equivalence after expected trimming

From the repository root, using the existing downloaded files:

```bash
python3 scripts/verify_adaptor_trimming.py final_assemblies/Cala2.assembly.cleaned.fasta.gz deposit_check/ncbi_dataset/data/GCA_001414265.2/*_genomic.fna Cala2.07.cleaning/Contamination.txt
python3 scripts/verify_adaptor_trimming.py final_assemblies/Noks1.assembly.cleaned.fasta.gz deposit_check/ncbi_dataset/data/GCA_001414525.2/*_genomic.fna Noks1.06.cleaning/Contamination.txt
```

The new helper applies each report's one-based inclusive terminal adaptor interval in memory to the named local record and compares exact sequence multisets independent of identifiers or order. Executed successfully by David on 14 December 2026 (script commit 0593c61). Results:

| Metric | Cala2 | Noks1 |
|---|---:|---:|
| trimmed_records | 11 | 10 |
| removed_bases | 354 | 334 |
| expected_only_records | 0 | 0 |
| deposited_only_records | 0 | 0 |
| exact_match_after_trimming | true | true |

Recompute QUAST and BUSCO on downloaded v2 FASTAs before finalising their contiguity and completeness values. The total lengths and record counts above already describe deposited sequences; historical N50 and BUSCO values still describe local cleaned FASTAs.
