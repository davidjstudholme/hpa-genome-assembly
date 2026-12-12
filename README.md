# Genome assembly of *Hyaloperonospora arabidopsidis* isolates Cala2 and Noks1

This repository records assembly, polishing, cleaning and quality assessment of two oomycete genome assemblies.

## Start here

| Resource | Contents |
| --- | --- |
| [Final assemblies](final_assemblies/) | Retained final assembly files |
| [Commands](commands.sh) | Historical read retrieval and assembly workflow |
| [Cala2 assemblies](Cala2.assemblies/) / [Noks1 assemblies](Noks1.assemblies/) | Alternative assemblies |
| [Cala2 BUSCO](Cala2.busco/) / [Noks1 BUSCO](Noks1.busco/) | Completeness assessment |
| [Cala2 Mash heatmap](Cala2.mash_heatmap.png) / [Noks1 Mash heatmap](Noks1.mash_heatmap.png) | Assembly comparisons |
| [Trycycler environment](trycycler_env.yaml), [BUSCO environment](busco_env.yaml), [Mash environment](mash_env.yaml) | Recorded software environments |

## Reproducibility

The command record includes machine-specific paths, file removal and manual assembly decisions. Review it before rerunning; it is not an unattended pipeline. Distinguish intermediate assemblies from the selected final sequences. Record accession versions and assembly provenance when reusing these data.
