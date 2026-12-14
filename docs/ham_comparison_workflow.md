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
