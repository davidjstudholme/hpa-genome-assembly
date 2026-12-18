# Competitive read recruitment to six bacterial MAGs

**Completed 18 December 2026.** This standalone technical analysis documents competitive recruitment across all seven public sequencing runs associated with *Hyaloperonospora arabidopsidis* isolates Cala2 and Noks1. It extends the earlier four-run analysis and makes the data available independently of any manuscript.

## Data and reproducibility

- [Per-run quality control (7 rows)](ham_mapping_seven_run_qc.tsv)
- [Per-MAG metrics (42 rows, original precision)](ham_mapping_seven_run_mag_metrics.tsv)
- [Derived mean depth per input Gb (42 rows)](ham_mapping_seven_run_normalised_depth.tsv)
- [Platform metadata](ham_run_platforms.tsv)
- [Read retrieval and mapping workflow](ham_read_mapping_workflow.md)
- [ENA retrieval script](../scripts/fetch_ham_reads.py), [mapping script](../scripts/map_ham_reads.py), [plotting script](../scripts/plot_ham_mapping.py)
- Original output tables archived from the server in commit `f584acb`.

The reference contains the following six non-redundant GenBank MAGs, plus both deposited oomycete assemblies GCA_001414265.2 (Cala2) and GCA_001414525.2 (Noks1) as competitive decoys. Hpa-800 was excluded because it is a duplicate of Hpa-799 chromosome 2.

| MAG | Genus | Assembly | Genome size (bp) |
| --- | --- | --- | ---: |
| Hpa-346 | *Xanthomonas* | [GCA_056989695.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_056989695.1/) | 5,301,905 |
| Hpa-609 | *Acidovorax* | [GCA_056989755.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_056989755.1/) | 6,074,442 |
| Hpa-799 | *Sphingobium* | [GCA_056989775.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_056989775.1/) | 5,221,616 |
| Hpa-523 | *Methylophilus* | [GCA_052173275.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_052173275.1/) | 3,372,929 |
| Hpa-508 | *Methylophilus* | [GCA_056989795.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_056989795.1/) | 3,208,624 |
| Hpa-387 | *Pseudomonas* | [GCA_056989735.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_056989735.1/) | 6,261,578 |

## Mapping protocol

- Verified raw ENA FASTQs, untrimmed, one run at a time; size and MD5 checked at retrieval.
- Minimap2 `-ax sr` for paired Illumina data and `-ax map-ont` for single-end Nanopore data. The combined reference was hashed (SHA256 `1e8227c46e436698f0f3636f15cb3e407269786a47e41ce630b878af5504815e`).
- Primary alignments only; minimum mapping quality 20 (excluding 255), aligned query fraction ≥80%, estimated identity ≥95% (Illumina) or ≥85% (Nanopore). Identity is 1 − NM/(M+I+D+=+X alignment columns). Paired mates are counted separately; no proper-pair or deduplication filter.
- Total reads and bases independently counted with SeqKit. Accepted alignments determine breadth (≥1×, ≥5×, ≥10×) and mean depth over all reference positions including zeros, counting aligned reference bases, not deletions. The aligned query base fraction uses all sequenced bases in the denominator.
- Local provenance archive retains exact commands, software versions, source file hashes, reference manifest and logs. Installed environment versions are recorded in the workflow; confirm actual runtime versions from that archive before citing them as such.
- Minimap2 citation: Li H. (2018), Bioinformatics, [doi:10.1093/bioinformatics/bty191](https://doi.org/10.1093/bioinformatics/bty191).

## Run summary

The two HiSeq 2000 libraries derive from historical samples prepared many years before the recent samples used for PromethION and NovaSeq X sequencing (sample preparation history confirmed by the study author, rather than inferred from archive release dates). Accordingly, the table and figure distinguish the two preparation periods. Recent sequencing runs are not assumed to represent independently prepared biological samples.

| Run | Isolate | Preparation period | Instrument | Reads | Sequenced bases | Accepted MAG reads | Accepted aligned query bases (%) |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: |
| [SRR3254743](https://www.ebi.ac.uk/ena/browser/view/SRR3254743) | Cala2 | Historical | HiSeq 2000 | 193,127,906 | 19,312,790,600 | 64,915 | 0.033 |
| [SRR3254744](https://www.ebi.ac.uk/ena/browser/view/SRR3254744) | Noks1 | Historical | HiSeq 2000 | 191,412,018 | 19,141,201,800 | 1,783,486 | 0.930 |
| [SRR34103947](https://www.ebi.ac.uk/ena/browser/view/SRR34103947) | Cala2 | Recent | PromethION | 6,309,884 | 25,014,519,568 | 132,227 | 2.933 |
| [SRR33638434](https://www.ebi.ac.uk/ena/browser/view/SRR33638434) | Cala2 | Recent | NovaSeq X | 138,095,546 | 20,714,331,900 | 3,529,708 | 2.543 |
| [SRR34108134](https://www.ebi.ac.uk/ena/browser/view/SRR34108134) | Noks1 | Recent | PromethION | 17,081,623 | 58,255,530,753 | 1,118,978 | 10.851 |
| [SRR33638550](https://www.ebi.ac.uk/ena/browser/view/SRR33638550) | Noks1 | Recent | NovaSeq X | 55,465,192 | 8,319,778,800 | 5,428,545 | 9.761 |
| [SRR33638551](https://www.ebi.ac.uk/ena/browser/view/SRR33638551) | Noks1 | Recent | NovaSeq X | 138,994,622 | 20,849,193,300 | 14,522,104 | 10.403 |
| **Total** | | | | **740,486,791** | **171,607,346,721** | **26,579,963** | |

Checks: 7 QC rows and 42 unique MAG/run pairs; read counts agree between per-run and MAG tables; primary/accepted counts reconcile; depth and breadth ranges and filter settings checked; identical reference hash in every row.

## Genome coverage, depth and normalised depth

![Seven-run heatmaps of genome coverage breadth, mean depth and normalised depth](../figures/ham_mapping_seven_runs.svg)

**A:** percentage of each reference covered at least once. **B:** raw mean depth across all reference bases. **C:** mean depth per gigabase of raw input sequence (×/Gb, decimal gigabase = 10⁹ bases). Both depth panels use logarithmic colour scales with untransformed numerical labels; each has its own scale. Historical HiSeq 2000 samples are displayed separately from the more recently prepared samples sequenced on PromethION and NovaSeq X; each panel uses the same colour scale across preparation periods. Labels rounded; the linked TSV contains full precision.

Generate the figure locally from the published tables without downloading FASTQs (Python, NumPy and Matplotlib):

```bash
python scripts/plot_ham_mapping.py \
    --normalised-output docs/ham_mapping_seven_run_normalised_depth.tsv
```

Outputs: `figures/ham_mapping_seven_runs.svg` and `figures/ham_mapping_seven_runs.png`. The optional `--normalised-output` writes the separate derived TSV; the original metric table is not modified. Historical subsets can be visualised by passing `--input` and `--output` (choose a different derived TSV path if exporting a subset).

## Normalisation for sequencing effort

The seven libraries contain 8.32–58.26 Gb of raw sequence. Divide the reported mean depth (×) by total bases in that run divided by 10⁹, using the independently counted raw FASTQ base total, not read counts or compressed file sizes:

`mean_depth_per_input_gb = mean_depth × 1e9 / total_bases`

This accounts for both sequencing effort and genome length (the latter already in the mean-depth denominator). Derived values are calculated from the archived mean depths, which are recorded to six decimal places. Coverage breadth remains unnormalised because it is nonlinear with sequencing effort. The metric differs from accepted aligned query bases as a percentage of all sequenced bases: the latter is a read-base fraction, not genome-length-normalised depth.

For example, recent Noks1 Hpa-346 (*Xanthomonas*) mean depths range from 72.5× to 532.3×, yet the normalised values are 8.72×/Gb (SRR33638550), 9.14×/Gb (SRR34108134) and 10.15×/Gb (SRR33638551). Historical Noks1 is 0.877×/Gb (SRR3254744), roughly 10–12-fold lower. The similarity across recent libraries is informative after accounting for sequencing effort, but does not establish identical microbial abundance or independent biological replicates; library preparation, platform, alignment filters, competitive recruitment and sample history remain confounded. Normalised recruitment is descriptive and must not be interpreted as absolute bacterial cell counts.

## Observations and caveats

### Evidence from independently prepared historical and recent samples

The historical Noks1 HiSeq library recruited reads across 99.78% of the Hpa-346 (*Xanthomonas*) reference (16.78× mean depth), 97.19% of Hpa-508 (*Methylophilus*; 15.64×), and 95.58% of Hpa-609 (*Acidovorax*; 3.97×). All three references are also extensively covered by the recent Noks1 libraries (at least 98.9% breadth). This independent recovery of related bacterial DNA from samples prepared many years apart provides evidence of recurring association with the Noks1 culture and argues against explaining these findings solely by contamination introduced during the recent sample preparation or sequencing. It does not exclude recurring contamination, establish uninterrupted persistence between sampling times, demonstrate viability, or prove identity of strains. Historical Cala2 support is substantially weaker, and the data do not establish an equivalent temporal pattern for every MAG in both cultures. Differences in library preparation and sequencing technology are confounded with sampling period; quantitative changes in abundance cannot be inferred.

### Other observations

- Both Nanopore libraries cover all six references extensively (92.9–100% at ≥1×, rounded).
- In Cala2, the historical HiSeq dataset covers only 0.2–44.6% of each reference; the NovaSeq X dataset covers 79.6–99.3% of five, but only 1.6% of Hpa-346 (*Xanthomonas*).
- All four Noks1 runs cover Hpa-346 extensively (99.8–100%, rounded). Cala2 Nanopore also covers 97.1% at 3.51× mean depth despite limited Illumina coverage.
- Both Noks1 NovaSeq X runs cover five references at 98.9–99.9%, but Hpa-523 has 82.3% and 45.1% breadth, respectively.
- The results quantify reference-specific recruitment, not absolute bacterial cell abundance, viability, species-level community composition or proof of exact strain persistence. Differences in libraries, sequencing effort, technology, filters and reference similarity affect results. Competition between the related *Methylophilus* MAGs may reduce uniquely assigned breadth. The decoys are not an exhaustive host/environmental reference panel. Runs are not formal biological replicates; no presence/absence threshold is imposed.

## Retention

The raw FASTQ copies were removed after the results and provenance were archived and verified; the public data can be retrieved again via the accession-specific workflow. No manuscript draft is included in this standalone analysis.
