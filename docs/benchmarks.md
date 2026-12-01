# Benchmarks

## Performance comparisons

The benchmarks compare runtime, memory use and HMM search results on ten
reference genomes. One comparison uses the same FeGenie HMMs in both programs;
a second uses each program's full library. A separate test measures the effect
of Efesto's search-concurrency limit.

| Configuration | Details |
|---|---|
| Measurement dates | 3–4 November 2026 |
| Software | Versions before Efesto v1.0.0; source identifiers are recorded with the results |
| Input | 37,633 proteins from 10 reference genomes |
| Data | [Measurements, checksums and software versions](data/comparison_20261104.json) |

Runtime and memory results apply to these configurations. They do not measure
annotation accuracy.

## Matched-library benchmark

The control used the same **37,633 Prodigal-called proteins from 10 reference
genomes**, the same HMMER 3.4 executable and **191 distinct searched HMMs** from
unmodified FeGenie commit `8efc74cabfd09680050e35b4deafc5db33e381fb`.
Gene prediction was performed once and excluded from these timings.

| Program | Runs | Wall time (s) | Sampled process-tree peak RSS (MiB) | ORFs annotated through HMMs |
|---|---:|---:|---:|---:|
| Efesto | 1 | 38.0 | 562.8 | 1,304 |
| FeGenie | 1 | 182.7 | 886.4 | 1,304 |

In this configuration, Efesto completed the workflow **4.82 times faster**,
with **36.5% lower** sampled peak RSS. Each program was measured once; repeated
runs would be needed to estimate variability.

### Agreement of the search results

All **1,910 paired HMMER tables** (191 profiles × 10 genomes) contained identical
non-comment hit rows after sorting: **3,235 raw hit rows**, corresponding to
**1,304 ORFs annotated through HMMs** in each workflow. Downstream differences
concerned category assignment and the additional BLAST stage:

- Seven ORFs had different category labels: six involved the MtrB
  oxidation/reduction category alias, and one involved an equal-bitscore
  PchH/FpvD assignment.
- FeGenie's built-in reference BLAST searches added **12 ORFs**. These are
  results from the BLAST stage, separate from the shared HMM matches.

### Benchmark setup

- Both programs received the same FAA files; Efesto also received matching
  Prodigal GFF coordinates. Both used all-results mode to bypass context filters;
  their other sequence checks, best-hit selection and output logic remained.
- The control reproduced upstream FeGenie's integer-formatted search thresholds.
  Efesto used an E-value limit of `<=0.1`, versus upstream `<0.1`; this boundary
  difference did not change the observed results. These are control settings,
  not Efesto's ordinary default thresholds.
- Both had a nominal four-CPU budget. Efesto ran at most two concurrent searches,
  with HMMER `--cpu 1`; FeGenie ran searches serially with `--cpu 4`.
  Search scheduling and CPU allocation differed between workflows.
- The original library contained 216 category paths. The upstream metadata lookup
  enabled 192 paths representing 191 distinct searched names. A duplicate MtrB
  profile occurred in two categories; 24 paths lacked cutoff metadata. The
  comparison therefore covers the 191 models searched by the FeGenie workflow.

The measured wall time covers each complete invoked protein-input workflow.
It includes **FeGenie's built-in BLAST searches and deliberate waits** in the
upstream code. Optional external evidence and R plotting were disabled.
The ratio therefore describes these workflows; it does not isolate HMMER speed.

## Full libraries: different scope

The full-library benchmark used the same proteins with **490 Efesto profiles**
and **191 FeGenie profiles**, with three runs per program. The Efesto configuration
preceded the two-search concurrency limit. Median measurements were:

| Program | HMMs searched per genome | Runs | Median wall time (s) | Median sampled peak RSS (MiB) |
|---|---:|---:|---:|---:|
| Efesto | 490 | 3 | 73.3 | 1707.9 |
| FeGenie | 191 | 3 | 187.9 | 884.8 |

These libraries were unequal: Efesto searched 490 profiles, versus 191 in the
FeGenie workflow. Efesto also received GFF coordinates; FeGenie's protein
workflow lacked a contig-name map and used singleton neighborhoods. Consequently,
annotation-count differences combine library scope and context behavior. They
cannot be interpreted as sensitivity or specificity differences.

The [library catalog](hmm_library.md) lists the profiles enabled in the current
version of Efesto.

## Memory optimization within Efesto

The memory benchmark compared two search-scheduling configurations using the
same 490-profile library, FAA/GFF inputs and command arguments. The revised
configuration allowed at most two simultaneous HMM searches, bounded job
submission and loaded protein sequences after the searches.

| Efesto configuration | Runs | Wall time (s) | Sampled peak RSS (MiB) | Retained annotations |
|---|---:|---:|---:|---:|
| Before optimization | 1 | 79.0 | 1753.7 | 1,632 |
| Two-search default | 1 | 143.4 | 1235.7 | 1,632 |

Sampled peak RSS decreased by **29.5%**, while wall time increased from
79.0 to 143.4 seconds. All 4,900 HMM searches completed successfully. The long TSV,
summary, cluster summary, heatmap matrix, GFF3 and protein FASTA were byte-identical
between configurations. See [performance and memory](performance.md) for the
current scheduling behavior and configuration guidance.

## Measurement environment and limits

The runs used macOS 26.3.1 on an ARM64 Mac15,6 with 11 logical CPUs and 36 GiB
RAM, Python 3.13.13, HMMER 3.4, Prodigal 2.6.3 and BLAST+ 2.16.0.
The benchmark data identify the Efesto source revisions by content hashes
and FeGenie by its commit identifier.

RSS is the sum for the timed wrapper and its live descendants, sampled using
`ps` approximately every 0.1 seconds plus sampling overhead. Shared pages can be
counted more than once; this is not PSS or exclusive physical memory. Brief peaks
can be missed. One MiB is 1,048,576 bytes. The monitor was outside the timed tree.

Runs were sequential with fresh output directories and no HMM result-cache reuse.
Filesystem caches were not flushed, CPU affinity and laptop load were not
controlled, and the matched-library and memory benchmarks had one run
per configuration. The ten reference genomes cover 40,197,383 bp; input identities,
ORF counts and SHA-256 checksums are in the downloadable summary.

These timing experiments do not estimate precision, recall or F1. Additional
annotations from a larger library require their own functional interpretation;
see [interpreting results](interpretation.md).
