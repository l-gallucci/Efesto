# Interpreting results

## What a hit supports

An accepted match identifies a protein-family relationship under the configured
search gates. Functional specificity depends on the profile and the evidence
behind its members. Consult the model's scope and functional references.

- Acquisition, resistance, homeostasis and regulation describe different roles.
- Generic transporter components do not determine substrate specificity.
- A shared domain can occur in paralogs with different genomic roles.
- DNA presence does not demonstrate expression, stress induction or activity.
- A missing hit can reflect incomplete assemblies, uncalled small genes or limited
  model coverage; it does not establish biological absence.

## Evidence and completeness

Match statistics, threshold type, neighborhood rules and optional checks are
reported separately. A model-specific cutoff controls search acceptance;
functional interpretation also depends on the profile and genomic context.
There is no combined score or global confidence threshold.

A neighborhood rule can require a minimum number of distinct model families;
passing it does not show that a complete or active pathway exists. Repeated
copies and genes from other systems do not become missing functional components.
See [separate evidence](evidence.md) for the availability, scope and meaning of
each observation.

## Practical reading order

1. Check the HMM identifier, model source, bitscore, E-value and effective threshold.
2. Inspect `retention_mode` and any applicable context-rule observations. Use
   `Efesto-filter-decisions.tsv` to trace why a selected HMM candidate was retained,
   excluded or rescued; see the [decision guide](evidence.md#filtering-outcomes).
3. Read optional-tool availability before interpreting a comparison or missing value.
4. Keep discordant observations visible; another result does not cancel them out.
5. Distinguish per-ORF counts from the cluster-count matrix before comparing samples.

For a minimum SUF rule, `satisfied_minimum` means that the configured minimum of
distinct model families was observed. It does not mean every SUF component exists.
Repeated copies of MtrA do not supply the other components of an MtrCAB system.
See [neighborhood evidence](evidence.md#neighborhood-evidence).

## Model-specific scope

Use the [source pages](hmm_library.md#sources) for family-specific interpretation
limits, exclusions and changes made in Efesto. Shared domains and transport
components require the appropriate partner genes and genomic context.

## Comparisons and publication

Compare the same proteins, library versions and filtering conditions. Distinguish
raw family assignment from the effects of genomic-context rules. Changes in
category naming or retention can change summaries without changing HMM scores.

Use independently labelled reference data to estimate annotation accuracy.
Metagenomic examples and runtime comparisons illustrate use and resource
requirements; they do not provide sensitivity or specificity estimates.
