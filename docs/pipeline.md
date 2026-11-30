# Pipeline

Efesto searches protein sequences against the selected HMM library, groups nearby
matches and applies family-specific context rules. It reports the retained
annotations together with match statistics and supporting observations.

```text
Assemblies                         Protein sequences
    │                                     │
Gene prediction                    Matching GFF, if available
    └───────────────┬─────────────────────┘
              HMMER searches
                    │
        Score and E-value thresholds
                    │
          Best accepted HMM per ORF
                    │
      Neighborhood and sequence filters
                    │
       Optional eggNOG candidate rescue
                    │
     Annotations, evidence and count matrices
```

## Inputs and gene prediction

`--fna_dir` accepts nucleotide assemblies. Efesto predicts genes with Pyrodigal-GV
by default; `--gene_caller pyrodigal` selects Pyrodigal. Use `--meta` for MAGs and
fragmented assemblies. Unchanged gene predictions can be reused on reruns.

`--faa_dir` accepts existing proteins. Supply matching CDS coordinates with
`--gff_dir` for grouping by contig, distance and strand. Without coordinates,
Efesto can infer ordinal proximity from Prodigal-style identifiers.
For a gene catalog, use `--catalog_mode` to treat proteins as independent
singletons. Catalog identifiers do not describe genomic neighborhoods.
See [input workflows](workflows.md).

## HMM search

Category selection determines which enabled models are searched. Both `active`
and `experimental` models run by default; deprecated and inactive models do not.
Each hit must pass the model-specific full-sequence bitscore cutoff, or the
generic floor of **30 bits** when no positive model cutoff exists. Every accepted
hit must also meet the E-value limit, **1e-5** by default.

Efesto selects the highest raw bitscore among accepted models for each ORF.
This is a best-hit assignment, not a probability comparison between families.
Use `--keep_tblout` to retain the HMMER tables when examining competing matches.
Cutoff provenance is described in the [model catalog](hmm_library.md#thresholds).

## Neighborhood and sequence filters

With coordinates, Efesto groups nearby hits using `--max_bp_gap` and optional
strand agreement. Individual systems can have tighter distance limits.
The default context rules derive from FeGenie, with additions for the other
families in Efesto. A library-local `operon_rules.json` selects custom rules.

Rules can require distinct components, allow specified single-gene matches or
use context to assign a category. Repeated copies of one model do not replace
different required components. Applicable sequence checks, such as Cyc2 length
and heme motifs, also affect retention. See [context rules](operon_rules.md).

`--all_results` bypasses context and second-pass sequence filters.
`--catalog_mode` bypasses neighborhood count requirements in the default engine
but keeps per-protein sequence checks. Search thresholds apply in both modes.

## Optional annotations and context

Matching eggNOG annotations can recover a first-pass rejected candidate when its
model is marked for confirmation. This applies to that candidate set, rather
than to every protein. Supply `--eggnog_annotations`, or use `--run_eggnog` with
an installed mapper and reference database.

UniOP adds predicted operon membership and available pair probabilities.
antiSMASH GFF3 inputs add overlaps with siderophore/metallophore regions.
These observations do not change hit retention.

## Results

- `Efesto-results-long.tsv`: one row per retained protein.
- `Efesto-filter-decisions.tsv`: selected candidates, filter outcomes and any rescue.
- `Efesto-context-evidence.tsv`: observed components and neighborhood requirements.
- Heatmap matrices: retained cluster counts and optional coverage summaries.
- FASTA/GFF3 exports: retained sequences and available coordinates.

Evidence is reported separately, without a combined confidence score. A family
match or a satisfied neighborhood rule does not demonstrate pathway activity.
See [evidence and decisions](evidence.md), [output files](output_formats.md) and
[interpretation](interpretation.md).

Use `efesto plot --input efesto_out/` to create heatmaps from a completed run.
[Resource settings](performance.md) control concurrent searches and CPU use.
