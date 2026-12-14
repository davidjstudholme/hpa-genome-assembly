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
