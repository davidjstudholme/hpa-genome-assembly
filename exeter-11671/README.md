# Exeter 11671 · Cala and Nox

[Illumina and Krona table](illumina.tsv) · [Nanopore summary](nanopore.tsv)

## Keep the two Nanopore labels separate

For each of Cala1–Cala4 and Nox1–Nox6, every field after the sample name in the P0183 NanoPlot CSV is identical between PAY46014 and PAY52038. Either set sums to 90,724 Mb at report precision. **Do not add the two totals or treat either as a verified unique yield.** The corresponding HTML plots differ in their rendered pixels for all 30 comparisons. The CSV alone cannot establish whether the figures were pooled, copied or otherwise shared. A corrected per-flow-cell export or read identifiers would resolve this.

The X0052 and X0062 Illumina tables each contain all ten labels plus Nc. The displayed 0.0 million for Nc is rounded. The P0183 Krona report for these libraries contains a root without child taxa, so it provides no taxonomic assessment.

The facility labels may describe individual libraries. Their numerical suffixes do not establish isolate identity. In particular, do not equate Nox1 with Noks1 or assign Cala2 to a specific [archived run](../docs/runs.tsv) without a pooling record.

## Reading the tables

The Illumina table joins the facility sequencing QC HTML and corresponding Krona HTML by full sample ID within each run. Per-mate duplication, GC, average length and sequence counts come from raw R1_001 and R2_001 rows in MultiQC General Statistics. Where available, sample fastp rows give the percentage of bases at Q30 or higher after filtering and the percentage of reads passing filters. Values retain display precision. Blank cells indicate unavailable fields.

Krona columns are the Root and “No hits” counts in dataset order. The denominator is the number screened, which can differ between reports. A no-hit count does not measure contamination or identify an organism.

NanoPlot columns use fields 1–4, 6, 8, 10 and 11 of the project 11671 P0183 summary CSV. Its header repeats a quality field and omits trailing columns. Both ambiguous quality columns are omitted. The last two values report the percentage of reads above Q10 and their yield in megabases.
