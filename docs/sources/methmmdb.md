# MetHMMDB

[Ciuchcinski and Dziurzynski](https://doi.org/10.1101/2024.12.26.629440) · [Original collection](https://github.com/kciuchcinski/MetHMMDB)

MetHMMDB contributes families associated with metal acquisition, homeostasis,
transport and resistance across multiple metals and metalloids. Refer to the
source publication and collection for model construction and original annotations.

{{source_summary_methmmdb}}

## Treatment in Efesto

- HMM parameters are imported without retraining.
- Categories separate acquisition and homeostasis from resistance. Shared-substrate
  families retain combined-metal labels; unresolved roles remain explicit.
- Selected overlapping variants, sparse training sets and category mismatches are
  excluded. Individual statuses and notes are recorded in the [registry](../../hmm_library/hmm_registry.tsv).
- Enabled imports do not have positive model-specific cutoffs in the bundled
  metadata. They use the [generic search gates](../hmm_library.md#thresholds),
  rather than individually calibrated GA thresholds.

A match to an ATPase, permease or efflux family does not by itself establish its
substrate or a resistance phenotype.

{{source_models_methmmdb}}
