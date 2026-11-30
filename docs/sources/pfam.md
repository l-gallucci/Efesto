# Pfam

[Pfam through InterPro](https://www.ebi.ac.uk/interpro/entry/pfam/) · [Pfam documentation](https://pfam-docs.readthedocs.io/)

Pfam supplies protein-family and domain HMMs. This page describes direct imports
labeled `pfam`; Pfam profiles obtained through [FeGenie](fegenie.md) or
[InterPro](interpro.md) retain those import labels.

{{source_summary_pfam}}

Source HMMs and full-sequence GA cutoffs are imported without retraining or de novo
threshold estimation.

| Direct import | Scope in Efesto |
|---|---|
| PF02657.22, SufE-related | `IronSulfur-Assembly`. The domain also occurs in CsdE; a match alone does not assign a protein to a SUF locus. |
| PF41493.1, LanD | Lanthanide-associated binding/handling. A family hit does not establish a complete transport mechanism. |
| PF04964.20, Flp/Fap pilin | Pilin-family evidence; a generic match does not demonstrate conductive pili or extracellular electron transfer. |

Version suffixes identify source-model revisions. A newer revision can change the
alignment, family boundaries or GA; the accession and threshold must be updated
together. Complete import metadata are in the [registry](../../hmm_library/hmm_registry.tsv).

{{source_models_pfam}}
