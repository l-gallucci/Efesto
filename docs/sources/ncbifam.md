# NCBI protein family models and TIGRFAMs

[NCBI Protein Family Models](https://www.ncbi.nlm.nih.gov/genome/annotation_prok/evidence/) · [TIGRFAMs](https://www.ncbi.nlm.nih.gov/refseq/annotation_prok/tigrfams/) · [Li et al. (2021)](https://doi.org/10.1093/nar/gkaa1105)

These imports contribute curated prokaryotic families. NCBIfam and TIGRFAM
identities are retained in model accessions. Refer to the provider's individual
records for construction, descriptions and supporting literature.

{{source_summary_ncbifam}}

Efesto imports the source HMMs without retraining and uses their full-sequence
GA thresholds, without de novo estimation.

| Imported families | Scope and Efesto treatment |
|---|---|
| IscS and SUF components | `IronSulfur-Assembly`: cofactor biogenesis, not a marker of iron respiration or current iron limitation. Related paralogs require context. |
| LanM | Lanthanide binding/handling; not a complete uptake system. |
| WtpA/B/C; TupA/B/C | Shared Mo/W or W-associated acquisition, according to the source family. TupA NF041772 has limited sensitivity across characterized family members; interpret it together with transporter context. |
| MbnA/B/C | Methanobactin-associated biosynthetic families. Default context filtering requires all three; the short MbnA precursor may be missed by gene calling. MbnA-like domains can also occur in fusions. |
| TIGR02275.1 | DHB-activating ligase family, including EntE/DhbE/VibE/VabE relatives. Imported with GA 723.55 bits; not a vanchrobactin-specific marker. |
| Regulation, stress and other acquisition families | Categories describe the provider-supported role; generic stress responses are not metal-specific phenotypes. |

A negative TupA or MbnA result does not establish absence of the corresponding
system. Source versions, thresholds and statuses are in the
[registry](../../hmm_library/hmm_registry.tsv).

{{source_models_ncbifam}}
