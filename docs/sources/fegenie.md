# FeGenie

[Garber et al. (2020)](https://doi.org/10.3389/fmicb.2020.00037) · [Original collection](https://github.com/Arkadiy-Garber/FeGenie)

FeGenie contributes profiles for iron redox, acquisition, heme handling,
siderophores, storage, regulation and magnetosomes, plus the basis of Efesto's
default genomic-context rules. Imported HMM parameters and published cutoffs
are retained unless a change is listed below. Refer to FeGenie for their construction.

{{source_summary_fegenie}}

## Changes in Efesto

| Profiles | Treatment |
|---|---|
| MtrA / MtoA | Original FeGenie profiles and 140-bit cutoffs. MtoA retains the source MtoA/PioA scope. |
| CymA | Replaced by an [Efesto-built profile](curated.md), marked experimental. |
| IsdG family 3; NRPS group 2 | Original profiles retained as experimental for long architecture or complementary alignment coverage. |
| ABC ATPase groups `FecE-PvuE-…-RhtA` and `FpuC-FhuC-…-HatC-ATPase`; `LbtU-LbtB-legiobactin_receptor` | Excluded in favor of overlapping FeGenie profiles. The ATPase replacements include FpuCD…, FpuD… and FbpC; the LbtU replacement is `LbtU_LbtB-legiobactin_receptor_2`. |
| AsbD / MbtC | Original entries excluded; K24111 / K04790 imported through [Tabuteau et al.](tabuteau.md) are retained. |
| VabE-specific entry | Excluded at its original 10000-bit cutoff. [TIGR02275.1](ncbifam.md) supplies DHB-ligase family evidence, not an exclusive vanchrobactin assignment. |
| Profile labeled FpvI | Mislabeled numerical duplicate of FpvH removed; FpvH retained. |
| PF16525-MHB | Replaced by an official source revision imported through [InterPro](interpro.md). |

FbpB family 2, IsdG family 2, IsdI, IroC and GACE_1843/1844/1847 are retained
with their original HMMs and source thresholds. GACE matches describe candidate
system components and require system-level interpretation.

## Functional labels

| Profiles | Efesto category |
|---|---|
| IroB | `Siderophore-Synthesis` |
| IroC, EntS, PvsC, PvdR/T | `Siderophore-Export` |
| PchH/I | `Siderophore-Transport` |
| BesA, IroD/VabH, IroE, FpvG/H, ViuB | `Siderophore-Utilization` |
| YqjH | `IronAcquisition-IronRelease`, covering ferric chelates beyond siderophores |
| PF06276 | `Siderophore-FunctionUnresolved`; experimental shared FhuF/NIS-related domain |
| PchR / PvdS | `Iron-Regulation` |

Full model identifiers, references and previous/current assignments are in the
[siderophore metadata](../../hmm_library/siderophore_metadata.tsv) and
[reclassification table](../../hmm_library/siderophore_reclassification.tsv).
A shared biosynthetic or transport family does not identify a unique ligand.
For pathway filtering, see [genomic-context rules](../operon_rules.md).
