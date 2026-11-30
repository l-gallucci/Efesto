# FeGenie

[Garber et al. (2020)](https://doi.org/10.3389/fmicb.2020.00037) · [Original collection](https://github.com/Arkadiy-Garber/FeGenie)

FeGenie contributes iron-related HMMs and the basis of the default genomic-context
rules. Its profiles cover iron oxidation and reduction, acquisition, siderophores,
heme handling, storage, regulation and magnetosome formation. Refer to FeGenie
for construction and thresholds of unchanged models.

{{source_summary_fegenie}}

## Functional assignments

| Families | Scope and Efesto category |
|---|---|
| MtrA / MtoA | Electron-transfer families. MtoA also targets PioA, following the FeGenie family definition; context informs iron-redox assignments. |
| IroB | Salmochelin biosynthesis; `Siderophore-Synthesis` |
| IroC, EntS, PvsC, PvdR/T | Siderophore-associated export; `Siderophore-Export` |
| PchH/I | Transport-associated components; `Siderophore-Transport` |
| BesA, IroD/VabH, IroE, FpvG/H, ViuB | Siderophore processing or iron release; `Siderophore-Utilization` |
| YqjH | Reduction of ferric chelates, including nonsiderophore substrates; `IronAcquisition-IronRelease` |
| PF06276 | Shared FhuF/NIS-related domain; `Siderophore-FunctionUnresolved` |
| PchR / PvdS | Siderophore-associated regulation; `Iron-Regulation` |
| GACE families | Candidate system components requiring neighborhood-level interpretation |

A shared biosynthetic enzyme or transporter does not identify a unique ligand.
See the [siderophore metadata](../../hmm_library/siderophore_metadata.tsv) for
family scope and [context rules](../operon_rules.md) for neighborhood requirements.

## Model changes in Efesto

| Models | Change |
|---|---|
| CymA | Uses an [Efesto-built experimental profile](curated.md) for a multifunctional respiratory family. |
| Two broad ABC ATPase groups and the first LbtU/LbtB profile | Overlapping entries omitted; other FeGenie profiles cover these families. |
| AsbD / MbtC | Uses K24111 / K04790 imported through [Tabuteau et al.](tabuteau.md). |
| VabE-specific entry | Replaced by [TIGR02275.1](ncbifam.md), representing the broader DHB-ligase family. |
| Entry labeled FpvI | Duplicate removed; the corresponding FpvH profile is present. |
| PF16525 | Uses Pfam PF16525.11 imported through [InterPro](interpro.md). |

{{source_models_fegenie}}
