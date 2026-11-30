# HMM library

Efesto combines published HMM collections and profiles built for the tool.
Each model retains its import source, accession, status, threshold and references.
A shared category does not make models functionally interchangeable.

{{catalog_summary}}

## Sources

Each source page describes its contribution and changes made in Efesto.
Construction details for unchanged imports remain with the original provider.
Counts describe the imported subset, not the complete upstream database.

{{source_table}}

## Status and thresholds

| Status | Ordinary run |
|---|---|
| `active` | Enabled, subject to category selection |
| `experimental` | Enabled; source-specific interpretation limits apply |
| `deprecated*` / `inactive*` | Excluded before search |

### Thresholds

| Model origin | Full-sequence cutoff |
|---|---|
| Direct Pfam/NCBIfam/TIGRFAM and enabled member-database imports through InterPro | GA from the source HMM; not estimated de novo |
| Models imported through other published collections | Collection-supplied operating cutoff, when available; it can differ from embedded GA |
| Efesto-built profiles | Efesto-selected operating threshold |
| No positive model-specific cutoff | Generic floor, 30 bits by default |

The E-value gate also applies (default `1e-5`). Where an HMM has separate sequence
and domain GA values, Efesto's runtime cutoff table uses the sequence value.
A model name, number of training records or passing score alone does not establish
a substrate, product or complete pathway.

## Categories and selectors

Categories distinguish acquisition, homeostasis, regulation, redox, synthesis and
resistance. Siderophore roles distinguish synthesis, uptake-associated transport,
export and utilization. Nutritional ferric-chelate reduction is recorded under
`IronAcquisition-IronRelease`; unresolved shared domains retain that uncertainty.

Examples: `--annotate Fe Cu Zn`, `--annotate Ln W`, or an exact canonical category.
`all` is the default. `metallophores` includes siderophore/metallophore synthesis;
resistance-specific selectors preserve their resistance meaning. See the
[command reference](command-reference.md) for all selectors.

{{category_table}}

## Model records

[hmm_registry.tsv](../hmm_library/hmm_registry.tsv) contains full identifiers,
accessions, NSEQ, sources, statuses, references and per-model notes.
[HMM-bitcutoffs.txt](../hmm_library/HMM-bitcutoffs.txt) supplies runtime thresholds;
[FeGenie-map.txt](../hmm_library/FeGenie-map.txt) supplies readable labels.
[siderophore_metadata.tsv](../hmm_library/siderophore_metadata.tsv) records shared-family
scope; [siderophore_reclassification.tsv](../hmm_library/siderophore_reclassification.tsv)
maps previous and current output assignments.

Import labels describe provenance, not a new license. See the
[source-condition table](../hmm_library/model_licenses.tsv) and
[third-party notices](third-party-notices.md).
For use, see [interpretation](interpretation.md), [context rules](operon_rules.md)
and [custom libraries](extending_the_library.md).
