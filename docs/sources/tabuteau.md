# Tabuteau et al.

[Tabuteau et al. (2025)](https://doi.org/10.1111/1462-2920.70218) · [Original collection](https://github.com/STabuteau/iron_cheese_metagenomes)

This collection contributes iron-acquisition and siderophore biosynthetic
profiles, including original models and KOfam-derived HMMs. Refer to the original
collection for construction and to [KofamKOALA](https://doi.org/10.1093/bioinformatics/btz859)
for KOfam profiles.

{{source_summary_tabuteau}}

## Treatment in Efesto

HMM parameters and supplied model cutoffs are retained. Category spellings are
normalized; selected overlapping or sparse entries remain excluded in the
[registry](../../hmm_library/hmm_registry.tsv).

| Profiles | Scope in Efesto |
|---|---|
| K24111 / K04790 | Retained AsbD / MbtC-family profiles; replace the corresponding excluded FeGenie entries. |
| CntK/L/M | `Metallophore-Synthesis`; the default context rule requires CntL+CntM, with CntK optional across products. |
| K14759 / PHYLLO | Experimental multifunctional quinone-biosynthesis family; not a specific siderophore marker. |
| K02014 / K02016 and other shared transport families | Component-level evidence without a unique ligand assignment. |

Individual NRPS/NIS or Cnt matches do not establish a complete pathway or identify
one siderophore/metallophore product. KOfam profiles retain their original
provider's conditions as well as their import provenance.

{{source_models_tabuteau}}
