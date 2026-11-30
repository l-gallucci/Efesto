# Visualisation

`efesto plot` creates static PDF/PNG heatmaps and self-contained interactive HTML
from the matrices of a completed Efesto run. It does not repeat annotation.

```bash
# Cluster-count and available coverage matrices
efesto plot --input efesto_out/ --out figures/

# Static PDF for a slide or manuscript
efesto plot --input efesto_out/ --type static --format pdf \
  --size a4 --orientation landscape --no_command --out figures/

# Interactive HTML for one matrix
efesto plot --input efesto_out/Efesto-heatmap-data.csv --type interactive
```

## Dependencies

The supplied environment includes the plotting dependencies. For another installation:

```bash
conda install -c conda-forge r-base r-optparse r-pheatmap r-plotly r-htmlwidgets pandoc
```

Static plots use `pheatmap`; interactive plots use `plotly` and `htmlwidgets`.
Pandoc is required for self-contained HTML. Static plotting does not require
plotly or Pandoc. The R script is bundled with release installations.

## What the matrices measure

| Input | Unit |
|---|---|
| `Efesto-heatmap-data.csv` | Distinct retained clusters per category and genome |
| The same file from a run with `--norm` | Clusters per 1,000 input proteins |
| `Efesto-coverage-heatmap.csv` | Sum of contig mean depths over retained hits |
| Coverage from a run with `--norm_coverage` | Sum of the configured coverage-per-million values over retained hits |

Two genes of the same category in one cluster contribute **one** cluster and
**two** retained ORFs. Use `Efesto-results-long.tsv` for gene counts.
Coverage summaries are DNA-based measures; see [coverage units](output_formats.md#coverage-normalisation).

Count matrices with a maximum above 10 use `log1p` for display. Coverage uses a
linear scale. Both renderers use Ward clustering on the display values and keep
zero-valued samples visible. Clustering summarizes the selected matrix and does
not estimate phylogenetic relationships.

Count normalization is read from the adjacent `Efesto-run.log`; keep it beside
the matrix, or provide `--run_log`. Coverage units are recorded in the CSV header.
State the unit and any normalization in figure captions.

## Plot options

| Option | Default | Purpose |
|---|---|---|
| `--input` | Required | Matrix CSV or Efesto output directory |
| `--out` | Input directory | Destination for figures |
| `--type` | `both` | `static`, `interactive` or `both` |
| `--format` | `both` | Static `pdf`, `png` or `both` |
| `--size` | `full` | `full`, `a4`, `half` or `auto` |
| `--orientation` | `portrait` | Page orientation |
| `--width`, `--height` | Page preset | Dimensions in inches |
| `--font` | `Helvetica` | Plot font |
| `--min_count` | `0` | Keep rows with a value above this threshold in at least one sample |
| `--no_cluster_rows`, `--no_cluster_cols` | Off | Disable clustering on the selected axis |
| `--no_command` | Off | Omit the run command caption |
| `--run_log` | Auto-detected | Explicit run log for units and captions |

`efesto plot --help` lists the options. The standalone
`scripts/plot_heatmap.R` interface remains available in source checkouts.

## Other analyses

For custom plots, use the long-format table and retain the distinction between
family assignments, functional categories and evidence availability:

```r
library(dplyr)
library(readr)

hits <- read_tsv("efesto_out/Efesto-results-long.tsv")
hits |> count(category, name = "retained_orfs")
```

See [interpretation](interpretation.md) for biological scope and limitations.
