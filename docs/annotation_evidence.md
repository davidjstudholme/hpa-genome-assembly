# Annotation evidence recovery

14 December 2026. Local directory inventory supplied by David from /data/djs217/PROJECTS/58_Hpa_genome_annotation.

Both isolates have BRAKER4 GFF3 files, RepeatMasker outputs, curated annotation variants and NCBI validation reports. Earlier project recollections also indicate Liftoff transfer from Emoy2, but the relationship between the workflows and the deposited annotations is unresolved. Do not describe the final annotation as exclusively Liftoff or BRAKER4 until verified.

## Candidate evidence

- Cala2: braker4_Cala2/final_NCBI_Cala2_AC4PPZ/Cala2_AC4PPZ_final.val and Cala2.BRAKER4.AC4PPZ.contig_renamed.no_nested.no_contained_cds.gff3 in the same directory. Alternative ACTS9Y and masked/unmasked variants exist.
- Noks1: braker4_Noks1/final_NCBI_Noks1_AC4FQO/Noks1_AC4FQO_final.val and Noks1.BRAKER4.AC4FQO.contig_renamed.no_nested.no_contained_cds.gff3 in the same directory. Other deduplicated and masked/unmasked variants exist.
- NCBI GFF3 candidates: ncbi_Cala2/Cala2.ncbi.gff3 and ncbi_Noks1/Noks1.ncbi.gff3. Their origin and accession versions are not yet verified.
- RepeatMasker: repeatmask_Cala2/Cala2.fa.out.gff and repeatmask_Noks1/Noks1.fa.out.gff.
- Reference: Hyaloperonospora_arabidopsidis.HyaAraEmoy2_2.0.63.gff3.

## Next checks

1. Download current GenBank v2 annotation GFF3 and genome metadata using NCBI Datasets; inspect accession versions, locus tags and feature counts. Absence of a GFF3 in the package is not proof that a local candidate was deposited.
2. Compare deposited gene/CDS coordinates, strand and sequence identifiers (using a verified contig mapping if necessary) against the candidate local GFF3s. Counts or matching locus-tag prefixes alone cannot establish identity.
3. Inspect corresponding validation reports and recover actual BRAKER4, RepeatMasker, Liftoff and table2asn commands and versions, evidence inputs and curation steps.
4. Keep annotation methods and gene counts provisional until provenance is established. A co-author review draft can circulate with a clearly flagged annotation query.

No annotation file contents or validation outcomes have yet been checked in this step. QUAST and BUSCO were reported run locally, but their outputs have not yet been supplied.

## Recovered results, 14 December

Local Liftoff products contain 14,041 Cala2 and 14,100 Noks1 gene and mRNA features; CDS segments number 27,453 and 27,554. Commands use Ensembl Protists release 63 Emoy2 GFF3 and soft-masked reference FASTA, deposited v2 targets, 16 threads and -copies (no -polish in recovered commands), followed by gffread and locus tag assignment. The final-feedback archive dated 2026-06-30 contains BRAKER4 curated GFF3, SQN, VAL, DR and feature tables for Cala2 AC4PPZ and Noks1 AC4FQO. Actual validation outcomes, BRAKER4 commands and submission/release status remain unknown. NCBI Datasets package requested with gff3 and protein contained neither. Do not describe these annotations as released.

## Annotation scope confirmed by David — 14 December 2026

BRAKER4 work was not submitted to NCBI and is excluded from the manuscript. Describe only Liftoff transfer from Emoy2 (Ensembl Protists release 63; -copies) and local gene-feature counts (14,041 Cala2, 14,100 Noks1). Do not claim public annotation release until verified. Treat gene models as provisional: reference transfer may miss divergent or isolate-specific genes, propagate reference annotation errors, and some transferred models have invalid ORFs. Genome-mode BUSCO internal stops warrant caution but do not directly assess Liftoff models. Private Word v6 uses the official Microbiology Society template with page numbering, revised annotation limitations, and no BRAKER4 author query. No new annotation work required before co-author circulation.
