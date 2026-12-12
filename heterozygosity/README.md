# Historical Hpa heterozygosity and coverage

[Research plan](../RESEARCH_HANDOVER.md#heterozygosity) · [Original PDF](Ha.heterozygosity.pdf) · [Archived R source](heterozygosity.R) · [Window tables](data/)

The archived tables compare **Cala2, Noks and Emoy2** against a shared reference labelled `hpaV8.3.renamed`. The R script calls the Noks table `noks1`. The filenames do not establish an assembly accession, read run or exact deduplication procedure. There is no evidence here that each isolate was compared to its own version 1 assembly.

The three window workbooks carry creation dates of 1 July 2014. The PDF metadata give 21 July 2016. The archive lists the R source and 100 scaffold PNGs under 7 June 2019. These are file dates, not sequencing dates. The original ZIP also contains a Cala2 assembly workbook and separate depth files. This directory preserves the three binned text inputs compressed losslessly, the R source, the PDF and two representative PNGs.

## Related scripts and provenance

The [cross-species heterozygosity repository](https://github.com/davidjstudholme/heterozygosity) includes an Emoy2 histogram input labelled `GCA_000173235.2`. Its original *Peronospora belbahrii* methods account describes non-overlapping windows and a 48–52% interval. The archived Perl script uses overlapping windows and a wider interval. Neither account establishes how the Hpa tables here were generated. The shared column name `bin50` alone cannot resolve that uncertainty.

## Original figures

![Four density plots for Noks1, Cala2, Emoy2 and Waco9](density.png)

The [PDF](Ha.heterozygosity.pdf) plots proportions of the most abundant (blue) and second-most abundant (red) observations. Cala2 shows a pronounced accumulation near equal proportions. Waco9 appears in the PDF but lacks a corresponding binned table in this archive. The source of these density curves cannot be established from the scaffold plotting script.

![Scaffold 1 showing extended near-baseline counts and coverage gaps](scaffold_1.png)

![Scaffold 50 showing elevated counts in different regions for Noks and Cala2](scaffold_50.png)

Scaffolds 1 and 50 illustrate contrasting patterns. The **upper panels** show jittered `bin50` values where both `bin66` and `bin75` equal zero. Blue squares represent Noks, green circles Emoy2 and red triangles Cala2. The plotted range is 0–20. The **lower panels** show window mean depth divided by the sample-wide median of window means, on a log scale with guides at 0.5, 1 and 2. Zero depth cannot appear on this scale. The horizontal coordinate is the window midpoint in bases.

The R source uses an unqualified `midpoint` for the first series and sets no random seed for jitter. It may depend on a previous R session. The two PNGs above are original exports. The R source does not define the allele bins or the upstream quality filters.

## Updated analysis of the archived tables

Each row spans 5,000 bp by inclusive coordinates. Adjacent windows advance 1,000 bp. The three tables share 73,300 exact scaffold/start/end keys. We counted retained windows with a positive `bin50` value, including counts beyond the old plot limits. A positive count is a historical proxy. No per-base heterozygosity estimate can be recovered from this calculation.

![Window percentages for the original filter, positive depth and matched windows](comparison.png)

| Sample | Median window depth | Original filter | Also positive depth | Same passing windows in all three |
| --- | ---: | ---: | ---: | ---: |
| Cala2 | 203.10 | 1,236 / 29,562 | 1,236 / 22,620 | 91 / 2,729 |
| Noks | 190.47 | 807 / 31,383 | 807 / 24,427 | 28 / 2,729 |
| Emoy2 | 30.47 | 262 / 13,242 | 262 / 6,279 | 118 / 2,729 |

**Why the denominator matters.** Emoy2 moves from the lowest proportion under the original filter to the highest in the shared subset. Only 3.7% of the common coordinates remain after the joint filter. This subset is highly selected and positive depth does not establish callability. Cala2 exceeds Noks in all three summaries, but these overlapping windows cannot establish a difference in per-base rates.

## Reproduce the updated figure

From this directory, use Python 3 for the [summary](summarise.py) and Matplotlib for the [chart](plot.py). The checksums cover decompressed bytes, including historical line endings. The chart command regenerates comparison.png.

```bash
work=$(mktemp -d)
for file in data/*.txt.gz; do
    gzip -cd "$file" > "$work/$(basename "$file" .gz)"
done
python3 summarise.py "$work" > "$work/windows.tsv" 2> "$work/inputs.sha256"
diff -u inputs.sha256 "$work/inputs.sha256"
diff -u windows.tsv "$work/windows.tsv"
python3 plot.py
```

[Full summary](windows.tsv) · [Input checksums](inputs.sha256). The update uses existing tabulations only. It does not incorporate new reads or the cleaned Cala2 and Noks1 assemblies.
