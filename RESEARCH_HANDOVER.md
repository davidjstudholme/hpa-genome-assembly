# Cala2 and Noks1 manuscript handover

Prepared 12 December 2026. [Evidence snapshot](https://github.com/davidjstudholme/hpa-genome-assembly/tree/9149530071ede03ee153674596a324e6534558a9) · [Assembly records](docs/assembly_records.md) · [Bacterial evidence](docs/associated_bacteria.md)

## Resume here

The working format is an *Access Microbiology* Technical Resource. The working title is **Improved genome assemblies of *Hyaloperonospora arabidopsidis* isolates Cala2 and Noks1**. Confirm the target and current author guidance before submission. Start from the latest author-held Word draft. It includes template instructions, a provisional data statement, a software list and several outline headings. Keep private drafts and the student report outside this repository.

**Current next task:** circulate co-author review draft. [Deposited v2 metrics](docs/deposited_v2_metrics.tsv) and exact trim verification are complete. Resolve annotation release status, internal BUSCO stops and sequencing provenance before submission.

## Authors

The author team confirmed by David on 14 December 2026 comprises Mahmut Tor (University of Worcester), Tsz Yau Wong (University of Exeter; middle author), and David J. Studholme (University of Exeter). Provisional byline: Mahmut Tor, Tsz Yau Wong, David J. Studholme; confirm first/last-author order, corresponding author, exact affiliations and CRediT contributions before submission.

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
