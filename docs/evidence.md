# Evidence and decisions

Efesto reports family matches, filtering outcomes and supporting observations in
separate columns and tables. There is no combined confidence score.

## Which checks affect annotations?

| Stage | Effect |
|---|---|
| HMMER thresholds | Accept matches that meet the applicable bitscore cutoff and E-value limit |
| Best-hit selection | Keep one accepted HMM per ORF, ranked by raw bitscore |
| Context and sequence rules | Retain, exclude or reassign candidates according to the selected rules |
| eggNOG rescue | Recover eligible, first-pass rejected candidates with matching informative annotations |
| UniOP | Add operon predictions and available pair probabilities |
| antiSMASH inputs | Add qualifying BGC overlaps |

UniOP and BGC observations do not change retention. The [pipeline](pipeline.md)
describes stage ordering and the [context reference](operon_rules.md) describes
the rules.

## Match statistics

`Efesto-results-long.tsv` contains one row per retained ORF.

| Field | Meaning |
|---|---|
| `hmm_stem`, `model_source`, `model_status` | Matched model, import source and registry status |
| `bitscore`, `evalue` | HMMER match statistics |
| `threshold_type` | `model_specific` for a positive model cutoff, otherwise `generic` |
| `bitscore_cutoff` | Model cutoff, zero when absent |
| `search_bitscore_cutoff` | Effective search threshold, including the generic fallback |
| `threshold_source` | Cutoff table or generic option used for the run |
| `retention_mode` | Context filtering, all-results mode, catalog mode or eggNOG rescue |

The default generic floor is **30 bits** and the E-value limit is **1e-5**.
Bitscores from different profiles are not a common probability scale.
`experimental` describes the model's scope or interpretation limits, not the
confidence of a particular hit.

## Filtering outcomes

`Efesto-filter-decisions.tsv` records each selected HMM candidate, including
excluded candidates and candidates later recovered by eggNOG. It preserves the
initial exclusion and the final outcome: `retained`, `excluded` or `rescued`.

For example, a protein can exceed its HMM cutoff but fail a neighborhood
requirement because other required components were not observed. This is an
exclusion under that rule, rather than evidence that the protein lacks any
metal-related function.

The decision table starts after threshold filtering and best-hit selection.
Subthreshold matches and competing assignments for the same ORF are available
only in the HMMER tables retained with `--keep_tblout`.
See [decision-table fields](output_formats.md#filter-decision-table).

## Neighborhood evidence

`Efesto-context-evidence.tsv` describes the retained neighborhoods: observed
models, copy counts, distances, coordinate availability and applicable rules.
It distinguishes components not observed from components not searched under the
chosen library or category selection.

| Rule result | Meaning |
|---|---|
| `satisfied_minimum` | Enough distinct required model types were observed |
| `anchor_observed` | The required anchor was observed |
| `trusted_lone_observed` | A permitted single-model match was observed |
| `not_satisfied` | The assessed neighborhood does not meet the requirement |
| `category_disambiguation_only` | Context informs the Mtr/Mto category assignment |
| `bypassed` | The selected mode bypasses the requirement |
| `not_evaluable_*` | Coordinates, searched models or post-rescue context are insufficient |

Three copies of MtrA count as one model type, rather than an MtrCAB system.
A SUF neighborhood meeting the configured minimum supports that rule without
establishing every component of a particular SUF variant.
This table describes retained hits; use the decision table to follow exclusions.
A satisfied rule does not demonstrate a complete or active pathway.

For known contig lengths, `distance_to_contig_edge_bp` reports the distance to
the nearest edge. A length inferred only from CDS coordinates is a lower bound,
so the edge distance remains blank. Proximity to an assembly boundary can help
interpret missing context in fragmented genomes.

## Optional observations

| Evidence | Scope |
|---|---|
| eggNOG name/KO comparison | Eligible candidates rejected by the first-pass filters |
| BGC overlap | Retained ORFs with coordinates and matching antiSMASH input |
| UniOP membership and pair probabilities | Genomes requested for operon prediction |

`Efesto-confirmation-candidates.tsv` includes both recovered and unretained
candidates. Only recovered candidates join the main annotation counts.
A whole-proteome eggNOG file does not automatically check every retained hit.

`Efesto-UniOP-pair-evidence.tsv` contains available probabilities for pairs whose
members are both retained hits. Zero is a valid value; missing pairs receive no
inferred probability. These predictions concern operon organization.

## Missing and inconclusive results

A status describes whether an observation was available, separately from its
interpretation. `not_requested`, `not_applicable`, `not_queried` and `failed` do
not establish biological absence. `completed` or `cached` describes execution or
reuse, rather than functional validation. A matching eggNOG name/KO comparison
is reported as `confirmed`; incompatible informative annotations as
`contradicted`; an inconclusive comparison as `neutral`.

Read columns by header name using the [output reference](output_formats.md).
Keep model scope, filtering decisions and unavailable data distinct when
interpreting [functional potential](interpretation.md).
