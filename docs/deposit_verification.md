# Deposited assembly verification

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
