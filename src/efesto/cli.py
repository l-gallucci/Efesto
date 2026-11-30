# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Efesto contributors.

"""
Efesto  —  HMM-based annotation of iron cycling and metal resistance genes
===================================================================================
Built on FeGenie (Garber et al. 2020). See README for full documentation.

New in this version (metagenome support):
  7.  Integrated Prodigal  --fna_dir triggers internal ORF prediction
  8.  Contig length filter  --min_contig_len
  9.  Relaxed operon thresholds  --relaxed_operons
  10. Coverage-per-million normalisation  --norm_coverage
  11. Contig column in all outputs
  12. Long-format tidy output  Efesto-results-long.tsv
"""

import argparse
import datetime
import os
import shutil
import sys
import time
from collections import defaultdict
from itertools import groupby
from pathlib import Path

from efesto import __version__
from efesto.resources import bundled_hmm_library
from efesto.clustering import _orf_to_contig, build_clusters
from efesto.coverage import build_contig_coverage, load_bams_tsv
from efesto.gene_calling import run_prodigal
from efesto.hmmer import HMMSearchError, collect_best_hits, run_all_hmmsearches
from efesto.identifiers import ProteinIdentifiers, scoped_id, write_id_map
from efesto.categories import canonical_category
from efesto.decisions import DECISION_SCHEMA, FilterDecisionLog
from efesto.io import (build_confirmation_map, build_contig_length_dict,
                                build_nseq_map, build_topology_expectation_map,
                                filter_categories, load_gff_dir,
                                load_registry, print_provenance, read_fasta,
                                read_cutoffs, read_map, VALID_ANNOTATE_TOKENS)
from efesto.operon import (_DEFAULT_OPERON_RULES,
                                    build_stem_gap_map, count_heme,
                                    filter_cluster_fegenie, filter_cluster_json,
                                    load_operon_rules, second_pass)
from efesto.bgc import parse_antismash_gff
from efesto.baktfold import (_parse_foldseek_results,
                                     run_foldseek)
from efesto.eggnog import (_parse_eggnog_annotations, confirm_hit, run_eggnog,
                                    write_flagged_faa)
from efesto.evidence import OUTPUT_SCHEMA, context_evidence, hit_evidence, rule_version
from efesto.topology import _parse_phobius_output, run_phobius
from efesto.uniop import (
    _uniop_context, build_prodigal_bakta_map, run_uniop, write_operon_structure)
from efesto.writers import (
    write_anvio_functions, write_anvio_misc_data, write_coverage_heatmap,
    write_gene_summary, write_gff3, write_heatmap, write_hit_faa, write_hit_fna,
    write_long_format, write_summary, write_summary_stats, write_context_evidence,
    write_uniop_pair_evidence)


def _groupby_genome(rows):
    """Group cluster-row dicts by their 'genome' key. Yields (genome, [rows])."""
    by_genome = defaultdict(list)
    for r in rows:
        by_genome[r["genome"]].append(r)
    return by_genome.items()


def _check_env(uniop_path: str = "uniop", eggnog_path: str = "emapper.py",
               phobius_path: str = "phobius.pl", foldseek_path: str = "foldseek") -> None:
    import importlib
    import subprocess

    OK   = "  [OK]  "
    WARN = "  [WARN]"
    FAIL = "  [FAIL]"
    pass_count = fail_count = 0

    print(f"\n{'─' * 60}")
    print("  Efesto — environment check")
    print(f"{'─' * 60}\n")

    # ── Required Python packages ───────────────────────────────────────────────
    print("Python packages:")
    for pkg in ("pyrodigal", "pyrodigal_gv", "numpy"):
        try:
            m = importlib.import_module(pkg)
            ver = getattr(m, "__version__", "?")
            print(f"{OK}{pkg}  {ver}")
            pass_count += 1
        except ImportError:
            print(f"{FAIL}{pkg}  — not found  (conda install {pkg.replace('_', '-')})")
            fail_count += 1

    # ── Required external tools ────────────────────────────────────────────────
    print("\nExternal tools (required):")
    for tool, flag in [("hmmsearch", "--version"), ("hmmbuild", "--version")]:
        path = shutil.which(tool)
        if path:
            try:
                out = subprocess.check_output([tool, flag], stderr=subprocess.STDOUT,
                                              text=True).splitlines()[0].strip()
                print(f"{OK}{tool}  ({out})  →  {path}")
            except Exception:
                print(f"{OK}{tool}  →  {path}")
            pass_count += 1
        else:
            print(f"{FAIL}{tool}  — not found  (conda install hmmer)")
            fail_count += 1

    # ── Optional external tools ────────────────────────────────────────────────
    print("\nExternal tools (optional):")

    samtools = shutil.which("samtools")
    if samtools:
        try:
            ver = subprocess.check_output(["samtools", "--version"],
                                          stderr=subprocess.STDOUT,
                                          text=True).splitlines()[0].strip()
            print(f"{OK}samtools  ({ver})  →  {samtools}")
        except Exception:
            print(f"{OK}samtools  →  {samtools}")
    else:
        print(f"{WARN}samtools  — not found  (needed for --bam / --depth only)")

    rscript = shutil.which("Rscript")
    if rscript:
        try:
            ver = subprocess.check_output(["Rscript", "--version"],
                                          stderr=subprocess.STDOUT,
                                          text=True).strip().splitlines()[-1]
            print(f"{OK}Rscript  ({ver})  →  {rscript}")
        except Exception:
            print(f"{OK}Rscript  →  {rscript}")
    else:
        print(f"{WARN}Rscript  — not found  (needed for scripts/plot_heatmap.R only)")

    # ── UniOP (manual install — no conda/pip package) ─────────────────────────
    print("\nUniOP (manual install required — no conda/pip release):")
    uniop_found = shutil.which(uniop_path) or (Path(uniop_path).exists()
                                                and not Path(uniop_path).is_dir())
    if uniop_found:
        print(f"{OK}UniOP  →  {uniop_path}")
        pass_count += 1
    else:
        print(f"{WARN}UniOP  — not found at '{uniop_path}'")
        print( "        Install: git clone https://github.com/hongsua/UniOP.git")
        print( "        Then use: efesto --operon_prediction --uniop_path /path/to/UniOP/src/UniOP")

    # ── eggNOG-mapper (optional — tier-2 confirmation, same environment) ──────
    print("\neggNOG-mapper (optional — conda install -c bioconda eggnog-mapper):")
    eggnog_found = shutil.which(eggnog_path) or (Path(eggnog_path).exists()
                                                  and not Path(eggnog_path).is_dir())
    if eggnog_found:
        print(f"{OK}eggNOG-mapper  →  {eggnog_path}")
        pass_count += 1
    else:
        print(f"{WARN}eggNOG-mapper  — not found at '{eggnog_path}'")
        print( "        Only needed for --run_eggnog (internal invocation).")
        print( "        --eggnog_annotations (reading an existing file) does not "
               "require it.")
        print( "        Safe to install into this same environment (python is "
               "capped <3.12 for exactly this reason):")
        print( "        conda install -c bioconda -c conda-forge eggnog-mapper")
        print( "        download_eggnog_data.py --data_dir /path/to/eggnog_db "
               "  # tens of GB, one-time")
        print( "        Then: efesto --run_eggnog --eggnog_db_dir /path/to/eggnog_db")

    # ── Phobius (optional — topology/motif tier, runs on every hit) ──────────
    print("\nPhobius (optional — manual install, no conda/pip release):")
    phobius_found = shutil.which(phobius_path) or (Path(phobius_path).exists()
                                                    and not Path(phobius_path).is_dir())
    if phobius_found:
        print(f"{OK}Phobius  →  {phobius_path}")
        pass_count += 1
    else:
        print(f"{WARN}Phobius  — not found at '{phobius_path}'")
        print( "        Only needed for --topology_check. Registry stems with "
               "no expected_topology/expected_heme_c set are unaffected either way.")
        print( "        Install: http://phobius.sbc.su.se/instructions.html")
        print( "        Then use: efesto --topology_check --phobius_path /path/to/phobius.pl")

    # ── Foldseek (optional — optional structural comparisons, conda install) ──
    print("\nFoldseek (optional — conda install -c bioconda -c conda-forge foldseek):")
    foldseek_found = shutil.which(foldseek_path) or (Path(foldseek_path).exists()
                                                      and not Path(foldseek_path).is_dir())
    if foldseek_found:
        print(f"{OK}Foldseek  →  {foldseek_path}")
        pass_count += 1
    else:
        print(f"{WARN}Foldseek  — not found at '{foldseek_path}'")
        print( "        Only needed for --run_struct_confirmation, scoped to the same "
               "small needs_confirmation-flagged subset as --run_eggnog.")
        print( "        Foldseek translates AA sequences to 3Di internally via ProstT5 "
               "(no separate torch/transformers dependency needed):")
        print( "        conda install -c bioconda -c conda-forge foldseek")
        print( "        foldseek databases ProstT5 /path/to/prostt5_weights tmp  "
               "  # one-time weights download")
        print( "        Also requires a small curated reference-structure DB "
               "(--foldseek_db_dir) — see docs/evidence.md, Scope of optional observations.")
        print( "        Then: efesto --run_struct_confirmation "
               "--foldseek_db_dir /path/to/db --prostt5_weights /path/to/prostt5_weights")

    # ── HMM library ───────────────────────────────────────────────────────────
    print("\nHMM library:")
    _bundled = bundled_hmm_library()
    if _bundled is not None:
        _cats = [d for d in _bundled.iterdir()
                 if d.is_dir() and not d.name.startswith((".", "_"))]
        n_hmm = sum(len(list(d.glob("*.hmm"))) for d in _cats)
        n_cat = len(_cats)
        print(f"{OK}bundled hmm_library/  →  {n_hmm} HMMs across {n_cat} categories")
        pass_count += 1
    else:
        print(f"{WARN}bundled hmm_library/ not found — pass --hmm_dir explicitly")

    # ── Summary ───────────────────────────────────────────────────────────────
    print(f"\n{'─' * 60}")
    if fail_count == 0:
        print(f"  All required dependencies OK  ({pass_count} checks passed)")
    else:
        print(f"  {fail_count} required dependency/ies MISSING — see FAIL lines above")
    print(f"{'─' * 60}\n")
    sys.exit(0 if fail_count == 0 else 1)


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "checkenv":
        uniop = next((sys.argv[i + 1] for i, a in enumerate(sys.argv)
                      if a == "--uniop_path" and i + 1 < len(sys.argv)), "uniop")
        eggnog = next((sys.argv[i + 1] for i, a in enumerate(sys.argv)
                       if a == "--eggnog_path" and i + 1 < len(sys.argv)), "emapper.py")
        phobius = next((sys.argv[i + 1] for i, a in enumerate(sys.argv)
                        if a == "--phobius_path" and i + 1 < len(sys.argv)), "phobius.pl")
        foldseek = next((sys.argv[i + 1] for i, a in enumerate(sys.argv)
                         if a == "--foldseek_path" and i + 1 < len(sys.argv)), "foldseek")
        _check_env(uniop, eggnog, phobius, foldseek)

    p = argparse.ArgumentParser(
        prog="efesto",
        description="Profile HMM annotation of metal cycling, acquisition and resistance genes",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ig = p.add_mutually_exclusive_group(required=True)
    ig.add_argument("--faa_dir", help="Directory of protein .faa files (matching GFF recommended)")
    ig.add_argument("--fna_dir",
                    help="Directory of nucleotide assemblies — Pyrodigal-based gene calling")
    p.add_argument("--version", action="version", version=f"Efesto {__version__}")
    p.add_argument("--faa_ext", default="faa")
    p.add_argument("--fna_ext", default="fna")
    p.add_argument("--meta", action="store_true",
                   help="Pyrodigal metagenomic mode (pre-trained models). "
                        "RECOMMENDED for MAGs and fragmented assemblies. "
                        "For complete/near-complete genomes, omit this flag. "
                        "Ref: Tang Li et al. 2022, Briefings in Bioinformatics.")
    p.add_argument("--gene_caller", default="pyrodigal-gv",
                   choices=["pyrodigal-gv", "pyrodigal"],
                   help="Gene prediction tool (default: pyrodigal-gv). "
                        "pyrodigal-gv: bacterial + viral models, best for mixed "
                        "or viral datasets. "
                        "pyrodigal: bacterial/archaeal models with "
                        "Prodigal-compatible output. "
                        "Both require the respective Python package to be installed.")
    p.add_argument("--gff_dir", help="Matching CDS GFF files for base-pair clustering")
    p.add_argument("--hmm_dir", default=None,
                   help="HMM library directory "
                        "(default: bundled hmm_library/ shipped with the package)")
    p.add_argument("--annotate", nargs="+", default=["all"],
                   metavar="TOKEN",
                   help="Select HMM categories to annotate. One or more tokens: "
                        "element-level (Fe, Cu, Zn, Mn, Ni, Co, Mo, As, Hg, "
                        "Cd, Cr, Ag, Te, Mg, Ln, W, multimetal) or process-level "
                        "(Fe-metabolism, Fe-resistance, Fe-acquisition, "
                        "Fe-reduction, Fe-oxidation, Fe-storage, Fe-regulation, "
                        "Cu-resistance, Mn-resistance, Ni-resistance, "
                        "As-resistance, Hg-resistance, Co-Zn-Cd-resistance, ...). "
                        "Use 'all' to annotate everything (default). "
                        f"Valid tokens: {', '.join(VALID_ANNOTATE_TOKENS)}")
    p.add_argument("--out", default="efesto_out")
    p.add_argument("--min_contig_len", type=int, default=0,
                   help="Skip ORFs on contigs shorter than this (bp). 0=no filter")
    p.add_argument("--max_gap", type=int, default=5,
                   help="Max ORF-index gap (index mode)")
    p.add_argument("--max_bp_gap", type=int, default=5000,
                   help="Max bp gap (GFF mode)")
    p.add_argument("--strand_aware", action="store_true")
    p.add_argument("--relaxed_operons", action="store_true",
                   help="Halve operon min_genes for contigs < --relaxed_threshold")
    p.add_argument("--relaxed_threshold", type=int, default=10000,
                   help="Contig length (bp) threshold for relaxed operon rules")
    p.add_argument("--all_results", action="store_true",
                   help="Report best HMM hits per ORF without operon-context filtering")
    p.add_argument("--catalog_mode", action="store_true",
                   help="Gene catalog mode: treat each ORF as its own singleton "
                        "cluster instead of inferring neighbors from header/index "
                        "adjacency (a deduplicated catalog's numbering reflects "
                        "catalog bookkeeping, not genomic position). This bypasses "
                        "co-occurrence count rules (FLEET >=5, siderophore >=2/3, "
                        "iron_transport >=2) and Mtr/Mto co-occurrence "
                        "disambiguation as a side effect — hits keep their "
                        "per-HMM default category. Bitscore cutoffs and Cyc2 still "
                        "apply per-ORF. Use when input is a deduplicated gene "
                        "catalog where genomic context is unavailable.")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--hmm_threads", type=int, default=1)
    p.add_argument("--zero_cutoff_min_bitscore", type=float, default=30.0,
                   help="Minimum bitscore applied to HMMs that have no model-specific "
                        "cutoff in the cutoff table (cutoff<=0.0). These hits are "
                        "reported with threshold_type=generic in the long-format output. "
                        "Set to 0 to disable (not recommended). Default: 30")
    p.add_argument("--max_evalue", type=float, default=1e-5,
                   help="Maximum E-value for every accepted hmmsearch hit, "
                        "in addition to the applicable full-sequence bitscore gate.")
    p.add_argument("--norm", action="store_true",
                   help="Normalise cluster-count heatmap per 1,000 input proteins")
    p.add_argument("--bam", help="Single BAM file (requires samtools >=1.10)")
    p.add_argument("--bams", help="TSV: genome<TAB>bam_path")
    p.add_argument("--depth",
                   help="Pre-computed depth file (jgi/BBMap/samtools/plain)")
    p.add_argument("--depths", help="TSV: genome<TAB>depth_path")
    p.add_argument("--norm_coverage", action="store_true",
                   help="Scale contig mean depths to coverage per million within each genome/sample")
    p.add_argument("--keep_tblout", action="store_true")
    p.add_argument("--normalize_hmms", action="store_true",
                   help="Convert any pre-HMMER3/f profiles in --hmm_dir to current "
                        "format using hmmconvert before running. Needed only once "
                        "after adding models built with HMMER < 3.1. "
                        "Safe to run repeatedly (skips already-current files).")
    # ── Operon prediction (UniOP) ─────────────────────────────────────────────
    p.add_argument("--operon_prediction", action="store_true",
                   help="Run UniOP operon prediction and produce "
                        "OperonStructure.tsv. Requires --fna_dir "
                        "(or nucleotide files) and UniOP installed.")
    p.add_argument("--uniop_path", default="uniop",
                   help="Path to UniOP executable (default: 'uniop', assumed in PATH)")
    # ── eggNOG-mapper tier-2 confirmation (needs_confirmation-flagged hits only) ──
    p.add_argument("--eggnog_annotations",
                   help="Path to an existing eggNOG-mapper *.emapper.annotations "
                        "file (e.g. one you already generated as part of a broader "
                        "annotation workflow). Used to confirm/contradict hits on "
                        "narrow-margin models flagged needs_confirmation in the "
                        "registry (currently sufA/sufD/sufE — see "
                        "docs/hmm_library_curation.md). Read-only: Efesto never "
                        "modifies this file. Takes priority over --run_eggnog if "
                        "both are given.")
    p.add_argument("--run_eggnog", action="store_true",
                   help="Run eggNOG-mapper internally, scoped only to the small set "
                        "of ORFs flagged needs_confirmation (never the whole "
                        "proteome). Requires eggnog-mapper installed (can be "
                        "installed into this same environment — its package pins "
                        "python<3.12, which this environment is already capped "
                        "under, see docs/installation.md) and "
                        "--eggnog_db_dir pointing at a downloaded eggNOG database "
                        "(users manage that download themselves — it is tens of GB "
                        "and not installed by Efesto). Ignored if "
                        "--eggnog_annotations is also given.")
    p.add_argument("--eggnog_path", default="emapper.py",
                   help="Path to emapper.py executable (default: 'emapper.py', "
                        "assumed in PATH). Only used with --run_eggnog.")
    p.add_argument("--eggnog_db_dir",
                   help="Path to a downloaded eggNOG-mapper reference database "
                        "directory. Only used with --run_eggnog.")
    p.add_argument("--export_flagged_faa",
                   help="Write a FASTA of every ORF flagged needs_confirmation to "
                        "this path, regardless of whether --run_eggnog/"
                        "--eggnog_annotations is used. Convenience for running your "
                        "own structure/annotation tool of choice (e.g. Baktfold, "
                        "ESMFold) on exactly the same small candidate set Efesto "
                        "flagged.")
    # ── Topology/motif consistency (runs on every hit, not just flagged ones) ──
    p.add_argument("--topology_check", action="store_true",
                   help="Report Phobius topology/signal-peptide predictions and "
                        "heme-motif consistency for retained hits with expectations "
                        "in the registry. Unlike eggNOG/Foldseek candidate searches, "
                        "this is not restricted to needs_confirmation models. "
                        "These observations do not change hit retention. Off by "
                        "default; requires Phobius for topology predictions. "
                        "See docs/evidence.md.")
    p.add_argument("--phobius_path", default="phobius.pl",
                   help="Path to phobius.pl executable (default: 'phobius.pl', "
                        "assumed in PATH). Only used with --topology_check.")
    # ── Optional structural comparisons (needs_confirmation-flagged hits only) ──
    p.add_argument("--run_struct_confirmation", action="store_true",
                   help="Search a curated Foldseek reference database for first-pass "
                        "rejected candidates flagged needs_confirmation. Requires "
                        "--foldseek_db_dir and Foldseek; ProstT5 can translate "
                        "sequences to the 3Di alphabet. Reports raw reference hits "
                        "and label comparisons, without independently recovering "
                        "dropped candidates. See docs/evidence.md.")
    p.add_argument("--foldseek_db_dir",
                   help="Path to a curated Foldseek reference-structure DB (built with "
                        "'foldseek createdb'). Only used with --run_struct_confirmation.")
    p.add_argument("--foldseek_path", default="foldseek",
                   help="Path to foldseek executable (default: 'foldseek', assumed in "
                        "PATH). Only used with --run_struct_confirmation.")
    p.add_argument("--prostt5_weights",
                   help="Path to downloaded ProstT5 weights (via "
                        "'foldseek databases ProstT5 <dir> <tmp>'). Only used with "
                        "--run_struct_confirmation.")
    p.add_argument("--foldseek_gpu", action="store_true",
                   help="Use GPU for Foldseek's internal ProstT5 translation "
                        "(--gpu 1). Only used with --run_struct_confirmation. "
                        "CPU fallback works but is slow — acceptable here since this "
                        "tier only ever touches the small flagged subset.")
    # ── Anvi'o output ─────────────────────────────────────────────────────────
    p.add_argument("--anvio", action="store_true",
                   help="Write Efesto-anvio-functions.tsv, compatible with "
                        "anvi-import-functions. gene_callers_id column contains ORF "
                        "names — map to integer IDs from your Anvi'o contigs database "
                        "before importing (see docs/anvio_integration.md).")
    p.add_argument("--bakta_gff_dir",
                   help="Directory of Bakta GFF3 files. When provided together with "
                        "--fna_dir, Efesto runs its Pyrodigal-based caller for HMM "
                        "search and UniOP, then maps ORF names to Bakta locus tags "
                        "via coordinate matching. Anvi'o import still requires mapping "
                        "these labels to the target database's integer gene IDs.")
    p.add_argument("--bgc_dir",
                   help="Directory of antiSMASH GFF3 output files (one per genome, "
                        "named <genome_stem>.gff3 or <genome_stem>.gff). Enables "
                        "reporting of overlaps with siderophore/metallophore BGC regions. Supply GFF3 "
                        "containing region/cluster features with product/type labels.")
    # Private benchmark interface: ordinary users cannot pass this argument.
    if os.environ.get("EFESTO_DEV_MODE") == "1":
        from efesto._dev import add_dev_arguments
        add_dev_arguments(p)
    args = p.parse_args()
    if args.threads < 1 or args.hmm_threads < 1:
        p.error("--threads and --hmm_threads must be positive")
    reference_catalog = None
    reference_config = getattr(args, "_dev_reference_catalog", None)
    if reference_config is not None:
        from efesto._reference_workflow import load_catalog
        try:
            reference_catalog = load_catalog(reference_config)
        except (OSError, ValueError, TypeError, KeyError) as error:
            p.error(str(error))
    dev_catalog = None
    dev_library = getattr(args, "_dev_fegenie_hmms", None)
    if dev_library is not None:
        if args.hmm_dir is not None or args.annotate != ["all"] or args.normalize_hmms:
            p.error("Development FeGenie mode cannot combine --hmm_dir, "
                    "--annotate subsets or --normalize_hmms")
        out = Path(args.out)
        if out.exists() and (not out.is_dir() or any(out.iterdir())):
            p.error("Development comparisons require a fresh or empty --out directory")
        from efesto._dev import load_fegenie_catalog
        try:
            dev_catalog = load_fegenie_catalog(dev_library)
        except (OSError, ValueError) as error:
            p.error(str(error))
        args.hmm_dir = str(dev_library.expanduser().resolve())

    if args.hmm_dir is None:
        _bundled = bundled_hmm_library()
        if _bundled is not None:
            args.hmm_dir = str(_bundled)
        else:
            sys.exit("[ERROR] --hmm_dir not set and bundled hmm_library/ not found. "
                     "Specify --hmm_dir /path/to/hmm_library explicitly.")

    _run_start = time.time()

    out_dir    = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    tblout_dir = out_dir / "_tblout_cache"
    tblout_dir.mkdir(exist_ok=True)
    gff_dir_path = None

    if args.fna_dir:
        fna_dir   = Path(args.fna_dir)
        fna_files = sorted(fna_dir.glob(f"*.{args.fna_ext}"))
        if not fna_files:
            sys.exit(f"[ERROR] No .{args.fna_ext} in {fna_dir}")
        try:
            faa_dir, gff_dir_path = run_prodigal(
                fna_files, out_dir,
                meta_mode=args.meta,
                threads=args.threads,
                gene_caller=args.gene_caller)
        except RuntimeError as error:
            sys.exit(f"[ERROR] {error}")
        faa_ext = "faa"
    else:
        faa_dir = Path(args.faa_dir)
        faa_ext = args.faa_ext
        if args.gff_dir:
            gff_dir_path = Path(args.gff_dir)
        else:
            print("[WARN] --faa_dir used without --gff_dir: falling back to "
                  "ordinal-index clustering. If using Bakta FAA files, this "
                  "will produce incorrect clusters because Bakta locus tags "
                  "(e.g. CJMEHH_00001) don't encode contig boundaries. "
                  "Add --gff_dir pointing to your Bakta GFF3 files.",
                  file=sys.stderr)

    faa_files = ([faa_dir / (fna.stem + ".faa") for fna in fna_files]
                 if args.fna_dir else sorted(faa_dir.glob(f"*.{faa_ext}")))
    if not faa_files:
        sys.exit(f"[ERROR] No .{faa_ext} in {faa_dir}")
    print(f"[INFO] {len(faa_files)} genome/bin FAA files")
    reference_evidence = None
    if reference_catalog is not None:
        from efesto._reference_workflow import run_reference_workflow
        print("[INFO] Development reference search and genomic context…")
        try:
            reference_evidence = run_reference_workflow(
                reference_catalog, faa_files=faa_files, gff_dir=gff_dir_path,
                out_dir=out_dir, threads=args.threads)
        except (OSError, ValueError, RuntimeError, KeyError, TypeError) as error:
            sys.exit(f"[ERROR] Development reference evidence failed: {error}")
        print(f"[INFO] Separate development evidence → {reference_evidence}")

    gene_map = read_map(str(Path(args.hmm_dir) / "efesto-map.txt"))
    if not gene_map:
        gene_map = read_map(str(Path(args.hmm_dir) / "FeGenie-map.txt"))
    if not gene_map:
        print(f"[WARN] No efesto-map.txt or FeGenie-map.txt found in {args.hmm_dir} — "
              f"gene names will show as raw HMM stems in all outputs.", file=sys.stderr)

    if args.normalize_hmms:
        from efesto.hmmer import normalize_hmm_library
        normalize_hmm_library(args.hmm_dir)

    if dev_catalog is None:
        cutoffs = read_cutoffs(str(Path(args.hmm_dir) / "HMM-bitcutoffs.txt"))
        registry = load_registry(args.hmm_dir)
    else:
        from efesto._dev import write_manifest
        _, cutoffs, registry, dev_manifest = dev_catalog
        write_manifest(out_dir / "_dev_fegenie_manifest.json", dev_manifest, args)
        print("[DEV] Original FeGenie profiles and integer search thresholds. "
              "Efesto downstream rules remain in effect.")
    nseq_map = build_nseq_map(registry)
    confirmation_map = build_confirmation_map(registry)
    topology_map = build_topology_expectation_map(registry)
    registry_by_stem = {r["stem"]: r for r in registry}
    _skip_statuses = {"deprecated", "inactive"}
    _active_stems = {
        r["stem"] for r in registry
        if r.get("status", "active") in ("active", "experimental")
    }
    # A stem is only deprecated if NO active/experimental row shares it — otherwise
    # a same-stem deprecated row would silently drop the live model.
    deprecated_stems = {
        r["stem"] for r in registry
        if any(r.get("status", "active").startswith(s) for s in _skip_statuses)
        and r["stem"] not in _active_stems
    }
    experimental_stems = {
        r["stem"] for r in registry
        if r.get("status", "active") == "experimental"
    }
    cat_hmms = defaultdict(list)
    h2c      = {}
    if dev_catalog is not None:
        cat_hmms = dev_catalog[0]
        h2c = {stem: category for category, hmms in cat_hmms.items()
               for stem, _ in hmms}
    else:
        for entry in sorted(Path(args.hmm_dir).iterdir()):
            if entry.is_dir() and not entry.name.startswith((".", "_")):
                for hf in sorted(entry.glob("*.hmm")):
                    if hf.stem in deprecated_stems:
                        continue
                    cat_hmms[canonical_category(entry.name)].append((hf.stem, hf))
                    h2c[hf.stem] = canonical_category(entry.name)
    if not cat_hmms:
        sys.exit(f"[ERROR] No HMM dirs in {args.hmm_dir}")
    cat_hmms  = filter_categories(cat_hmms, args.annotate)
    if not cat_hmms:
        sys.exit("[ERROR] --annotate filter removed all categories — check tokens")
    total_hmms = sum(len(v) for v in cat_hmms.values())
    print_provenance(args.annotate, registry, cat_hmms)
    print(f"[INFO] {total_hmms} HMMs across {len(cat_hmms)} categories")
    active_exp = experimental_stems & {hf.stem
                                       for hmms in cat_hmms.values()
                                       for _, hf in hmms}
    if active_exp:
        print(f"[WARN] {len(active_exp)} experimental models active "
              f"(experimental status in the registry — inspect source evidence): "
              f"{', '.join(sorted(active_exp))}", file=sys.stderr)
    operon_rules, report_all_pats, json_mode = load_operon_rules(args.hmm_dir)
    _active_rules     = operon_rules if operon_rules else _DEFAULT_OPERON_RULES
    stem_gap_map       = build_stem_gap_map(_active_rules, gene_map)

    # BGC map: populated only when --bgc_dir is given
    bgc_map = {}

    contig_lengths = {}
    known_contig_lengths = {}
    if gff_dir_path or args.fna_dir:
        print("[INFO] Loading contig lengths…")
        contig_lengths, known_contig_lengths = build_contig_length_dict(
            faa_files,
            gff_dir=gff_dir_path,
            fna_dir=Path(args.fna_dir) if args.fna_dir else None,
            fna_ext=args.fna_ext if args.fna_dir else "fna", return_exact=True)
        n_cl = sum(1 for f in faa_files if f.name in contig_lengths)
        print(f"       {n_cl}/{len(faa_files)} genomes have contig length data")

    genome_coords = {}
    if gff_dir_path:
        print(f"[INFO] Loading GFF from {gff_dir_path}…")
        genome_coords = load_gff_dir(gff_dir_path, faa_files)
        print(f"       {sum(1 for f in faa_files if f.name in genome_coords)}"
              f"/{len(faa_files)} with GFF")
    elif args.catalog_mode:
        print("[INFO] No GFF + catalog_mode: each ORF treated as its own "
              "singleton cluster (no adjacency inferred)")
    else:
        print("[INFO] No GFF: using ORF-index clustering (FeGenie-compatible)")

    print(f"[INFO] Launching hmmsearch ({args.threads} threads, "
          f"{args.hmm_threads} per job)…")
    try:
        run_all_hmmsearches(faa_files, cat_hmms, cutoffs, tblout_dir,
                            args.threads, args.hmm_threads,
                            zero_cutoff_min_bitscore=args.zero_cutoff_min_bitscore)
    except (HMMSearchError, OSError, ValueError) as error:
        p.exit(1, f"[ERROR] {error}\n")
    print("[INFO] Collecting best HMM hits…")
    best_hit = collect_best_hits(faa_files, cat_hmms, tblout_dir,
                                 cutoffs=cutoffs, max_evalue=args.max_evalue)

    # HMMER reads the FAA files itself. Load sequences only after searches
    # finish so that their memory does not overlap the HMMER workers' peak.
    print("[INFO] Loading protein sequences…")
    seq_dict = {faa.name: read_fasta(str(faa)) for faa in faa_files}
    identifiers = ProteinIdentifiers(seq_dict)

    print("[INFO] Clustering and filtering…")
    if args.min_contig_len > 0:
        print(f"       Skipping contigs < {args.min_contig_len} bp")
    if args.relaxed_operons:
        print(f"       Relaxed thresholds for contigs < {args.relaxed_threshold} bp")
    cluster_id = 0
    final_rows = []
    n_filt     = 0
    # needs_confirmation hits dropped by tier-1 operon filtering (e.g. a lone
    # sufA hit with no sufB/sufC/sufS support nearby) — candidates for the
    # tier-2 (eggNOG) rescue pass run once after the main clustering loop.
    pending_confirmation = []
    decision_log = FilterDecisionLog(directory=out_dir)
    context_version = rule_version(_active_rules, report_all_pats)
    context_engine = "json" if json_mode else "fegenie_derived"

    for faa in faa_files:
        genome    = faa.name
        orf_hits  = best_hit.get(genome, {})
        if not orf_hits:
            continue
        orf_coords = genome_coords.get(genome, {})
        clen       = contig_lengths.get(genome, {})
        def candidate_row(orf, hit, raw_cluster_id):
            contig = (orf_coords[orf]["contig"] if orf in orf_coords else _orf_to_contig(orf))
            return {
                "cat": hit["cat"], "genome": genome, "contig": contig, "orf": orf,
                "hmm_stem": hit["hmm_stem"], "bitscore": hit["bitscore"],
                "cutoff": cutoffs.get(hit["hmm_stem"], 0), "evalue": hit["evalue"],
                "threshold_type": hit["threshold_type"],
                "search_bitscore_cutoff": max(cutoffs.get(hit["hmm_stem"], 0) if cutoffs.get(hit["hmm_stem"], 0) > 0 else args.zero_cutoff_min_bitscore, 0),
                "threshold_source": "model_cutoff_table" if cutoffs.get(hit["hmm_stem"], 0) > 0 else "generic_search_option",
                "model_source": registry_by_stem.get(hit["hmm_stem"], {}).get("source", "unknown"),
                "model_status": registry_by_stem.get(hit["hmm_stem"], {}).get("status") or "unknown",
                "retention_mode": "all_results" if args.all_results else "catalog" if args.catalog_mode else "context_filter",
                "cluster_id": raw_cluster_id, "contig_len": clen.get(contig, 0),
                "model_nseq": nseq_map.get(hit["hmm_stem"], ""),
            }
        if args.min_contig_len > 0:
            before   = len(orf_hits)
            missing_lengths = set()
            kept_hits = {}
            for orf, hit in orf_hits.items():
                contig = orf_coords.get(orf, {}).get("contig") or _orf_to_contig(orf)
                length = clen.get(contig)
                if length is None:
                    missing_lengths.add(contig)
                if length is None or length >= args.min_contig_len:
                    kept_hits[orf] = hit
                else:
                    event = dict(stage="contig_length", rule_id="MIN_CONTIG_LENGTH",
                                 rule_type="minimum_length", status="failed", reason_code="short_contig",
                                 applies_to_orfs=[orf], excluded_orfs=[orf],
                                 observed_length=length, minimum_length=args.min_contig_len)
                    decision_log.record([candidate_row(orf, hit, "")], [event], [], [],
                                        engine=context_engine, version=context_version,
                                        coordinate_orfs=orf_coords, known_contigs=known_contig_lengths.get(genome, {}),
                                        min_contig_len=args.min_contig_len)
            if missing_lengths:
                print(f"[WARN] {genome}: contig length unavailable for "
                      f"{len(missing_lengths)} hit-bearing contig(s); these hits "
                      "were retained without length filtering.", file=sys.stderr)
            orf_hits = kept_hits
            n_filt += before - len(orf_hits)
        raw_clusters = build_clusters(
            genome, orf_hits, orf_coords,
            args.max_gap, args.max_bp_gap, args.strand_aware,
            stem_gap_map=stem_gap_map, catalog_mode=args.catalog_mode)
        for orf_group in raw_clusters:
            cluster_rows = []
            for orf in orf_group:
                hit = orf_hits.get(orf)
                if hit is None:
                    continue
                cluster_rows.append(candidate_row(orf, hit, cluster_id))
            if not cluster_rows:
                cluster_id += 1
                continue
            min_clen = (
                min(r["contig_len"] for r in cluster_rows if r["contig_len"] > 0)
                if any(r["contig_len"] > 0 for r in cluster_rows) else None)
            rel_thr = args.relaxed_threshold if args.relaxed_operons else 0
            decisions = []
            if json_mode:
                filtered = filter_cluster_json(
                    cluster_rows, operon_rules, report_all_pats,
                    args.all_results, contig_len=min_clen,
                    relaxed_threshold=rel_thr, decisions=decisions)
            else:
                filtered = filter_cluster_fegenie(
                    cluster_rows, report_all_pats,
                    args.all_results, catalog_mode=args.catalog_mode, decisions=decisions)
            context_rows = filtered
            filtered = second_pass(filtered, h2c, seq_dict,
                                   args.all_results, catalog_mode=args.catalog_mode, decisions=decisions)
            decision_log.record(cluster_rows, decisions, context_rows, filtered,
                                engine=context_engine, version=context_version,
                                coordinate_orfs=orf_coords, catalog_mode=args.catalog_mode,
                                known_contigs=known_contig_lengths.get(genome, {}),
                                min_contig_len=args.min_contig_len)
            if confirmation_map:
                kept_orfs = {r["orf"] for r in filtered}
                for r in cluster_rows:
                    if r["orf"] not in kept_orfs and r["hmm_stem"] in confirmation_map:
                        pending_confirmation.append(dict(r))
            for r in filtered:
                r["gene_name"]   = gene_map.get(r["hmm_stem"], r["hmm_stem"])
                r["sequence"]    = seq_dict.get(genome, {}).get(r["orf"], "")
                r["heme_motifs"] = count_heme(r["sequence"])
                final_rows.append(r)
            cluster_id += 1

    if n_filt:
        print(f"[INFO] {n_filt} ORFs removed (short contig)")

    # ── Tier-2 rescue pass: eggNOG confirmation for needs_confirmation hits ──
    # dropped by tier-1 operon filtering (e.g. a lone sufA hit with no
    # sufB/sufC/sufS support nearby). Scoped only to pending_confirmation —
    # never the whole proteome. See docs/hmm_library_curation.md.
    eggnog_hits = {}
    foldseek_hits = {}
    eggnog_status = "not_requested"
    foldseek_status = "not_requested"
    if pending_confirmation:
        write_id_map(out_dir / "Efesto-protein-id-map.tsv", pending_confirmation, final_rows)
        print(f"[INFO] {len(pending_confirmation)} needs_confirmation hit(s) "
              f"dropped by operon filtering — checking tier 2 (eggNOG)…")

        if args.export_flagged_faa:
            written = identifiers.write_fasta(args.export_flagged_faa, pending_confirmation)
            print(f"[INFO] Wrote {written} flagged ORF(s) to {args.export_flagged_faa}")

        annotations_path = None
        if args.eggnog_annotations:
            annotations_path = args.eggnog_annotations
            eggnog_status = "provided" if Path(annotations_path).is_file() else "failed"
        elif args.run_eggnog:
            flagged_faa_tmp = out_dir / "efesto_flagged_candidates.faa"
            identifiers.write_fasta(flagged_faa_tmp, pending_confirmation)
            annotations_path = run_eggnog(
                flagged_faa_tmp, out_dir, eggnog_path=args.eggnog_path,
                db_dir=args.eggnog_db_dir)
            eggnog_status = "completed" if annotations_path else "failed"

        if annotations_path:
            try:
                eggnog_hits = identifiers.group_hits(
                    _parse_eggnog_annotations(annotations_path), pending_confirmation,
                    allow_raw=bool(args.eggnog_annotations))
            except ValueError as error:
                p.exit(1, f"[ERROR] {error}\n")

        n_confirmed = 0
        for r in pending_confirmation:
            info = confirmation_map.get(r["hmm_stem"], {})
            verdict = confirm_hit(info.get("gene_name", ""), info.get("kegg_ko", []),
                                  eggnog_hits.get(r["genome"], {}).get(r["orf"]))
            if verdict != "confirmed":
                continue
            genome = r["genome"]
            r["gene_name"]      = gene_map.get(r["hmm_stem"], r["hmm_stem"])
            r["sequence"]       = seq_dict.get(genome, {}).get(r["orf"], "")
            r["heme_motifs"]    = count_heme(r["sequence"])
            r["retention_mode"] = "eggnog_rescue"
            r["cluster_id"]     = cluster_id
            r["tier2_rescued"]  = True
            final_rows.append(r)
            cluster_id += 1
            n_confirmed += 1
        if eggnog_hits:
            print(f"[INFO] Tier 2: {n_confirmed}/{len(pending_confirmation)} "
                  f"rescued (eggNOG-confirmed); rest stay dropped "
                  f"(contradicted or no informative eggNOG hit)")
        else:
            print("[INFO] Tier 2: no eggNOG data available "
                  "(pass --eggnog_annotations or --run_eggnog to enable) — "
                  "all pending hits stay dropped")

        # ── Foldseek/ProstT5 structural comparisons ────────────
        # Search only pending candidates; report raw reference hits, not a functional score.
        if args.run_struct_confirmation:
            if not args.foldseek_db_dir:
                foldseek_status = "input_unavailable"
                print("[WARN] --run_struct_confirmation given without "
                      "--foldseek_db_dir — structural search unavailable", file=sys.stderr)
            else:
                struct_faa_tmp = out_dir / "efesto_struct_candidates.faa"
                identifiers.write_fasta(struct_faa_tmp, pending_confirmation)
                results_path = run_foldseek(
                    struct_faa_tmp, args.foldseek_db_dir, out_dir,
                    foldseek_path=args.foldseek_path,
                    prostt5_weights=args.prostt5_weights, gpu=args.foldseek_gpu)
                foldseek_status = "completed" if results_path else "failed"
                if results_path:
                    foldseek_hits = identifiers.group_hits(
                        _parse_foldseek_results(results_path), pending_confirmation)
                    print(f"[INFO] Foldseek: ran on "
                          f"{len(pending_confirmation)} pending hit(s), "
                          f"{sum(map(len, foldseek_hits.values()))} structural hit(s) found")
                else:
                    print("[WARN] Foldseek: did not run — no structural result", file=sys.stderr)

    # ── Topology/motif tier: checks every hit with an expectation set ────────
    # Not scoped to confirmation candidates — cheap enough
    # (one batched Phobius call, only over hits whose stem actually declares
    # expected_topology/expected_heme_c) to run unconditionally. Placed after
    # the tier-2 rescue pass so any eggNOG-rescued single-gene clusters are
    # included too.
    phobius_hits = {}
    phobius_queries = set()
    phobius_status = "not_run" if args.topology_check else "not_requested"
    if args.topology_check and topology_map and final_rows:
        applicable = {scoped_id(r["genome"], r["orf"]): r["sequence"] for r in final_rows
                     if r["hmm_stem"] in topology_map and r.get("sequence")}
        if applicable:
            phobius_queries = set(applicable)
            topo_faa_tmp = out_dir / "efesto_topology_candidates.faa"
            with open(topo_faa_tmp, "w") as fh_out:
                for orf_id, seq in applicable.items():
                    fh_out.write(f">{orf_id}\n{seq}\n")
            topo_out = out_dir / "efesto_topology.phobius"
            phobius_result = run_phobius(topo_faa_tmp, topo_out,
                                         phobius_path=args.phobius_path)
            phobius_status = "completed" if phobius_result else "failed"
            if phobius_result:
                phobius_hits = identifiers.group_hits(
                    _parse_phobius_output(phobius_result), final_rows)
                print(f"[INFO] Topology check: Phobius ran on {len(applicable)} "
                      f"hit(s) with an expected_topology/expected_heme_c set")
            else:
                print("[WARN] --topology_check given but Phobius did not run "
                      "— Phobius evidence unavailable; motif observations remain available", file=sys.stderr)
    elif args.topology_check and not topology_map:
        print("[INFO] --topology_check given but no registry stem sets "
              "expected_topology/expected_heme_c — nothing to check")

    final_rows.sort(key=lambda r: (r["cluster_id"], r["orf"]))
    norm_dict   = ({faa.name: len(seq_dict.get(faa.name, {})) for faa in faa_files}
                   if args.norm else None)
    all_genomes = sorted(f.name for f in faa_files)

    # ── Bakta ↔ Prodigal coordinate mapping ──────────────────────────────────
    # Built BEFORE writing outputs so all files use Bakta IDs when available.
    prodigal_to_bakta = {}
    if args.bakta_gff_dir:
        if gff_dir_path:
            print("[INFO] Building Prodigal↔Bakta coordinate map…")
            prodigal_faa_dir = gff_dir_path.parent / "faa"
            if not prodigal_faa_dir.exists():
                prodigal_faa_dir = out_dir / "_prodigal" / "faa"
            prodigal_to_bakta = build_prodigal_bakta_map(
                args.bakta_gff_dir, str(prodigal_faa_dir), faa_files)
            if not prodigal_to_bakta:
                print("[WARN] Prodigal↔Bakta mapping returned empty. "
                      "Check that --bakta_gff_dir contains .gff3 files whose "
                      "basenames match your genome FAA files.", file=sys.stderr)
        else:
            print("[WARN] --bakta_gff_dir requires --fna_dir so that Prodigal GFF "
                  "files are available for coordinate matching. "
                  "Bakta mapping skipped.", file=sys.stderr)

    if prodigal_to_bakta:
        n_mapped = 0
        for r in final_rows:
            b_map    = prodigal_to_bakta.get(r["genome"], {})
            bakta_id = b_map.get(r["orf"])
            if bakta_id:
                r["bakta_id"] = bakta_id
                n_mapped += 1
            else:
                r["bakta_id"] = r["orf"]
        n_total = len(final_rows)
        print(f"[INFO] Bakta IDs applied: {n_mapped}/{n_total} HMM hits mapped "
              f"({(n_mapped / n_total * 100) if n_total else 0:.1f}%)")
        if n_mapped == 0:
            print(f"[WARN] No HMM hits could be mapped to Bakta IDs. "
                  f"Check that Prodigal GFF basenames match FAA basenames.",
                  file=sys.stderr)
            sample_orfs    = [r["orf"] for r in final_rows[:3]]
            sample_genome  = final_rows[0]["genome"] if final_rows else "?"
            sample_map_keys = list(prodigal_to_bakta.get(sample_genome, {}).keys())[:3]
            print(f"       Sample orf names  : {sample_orfs}", file=sys.stderr)
            print(f"       Sample map keys   : {sample_map_keys}", file=sys.stderr)
    else:
        for r in final_rows:
            r["bakta_id"] = r["orf"]
        print("[INFO] No Bakta mapping — orf column contains Prodigal ORF names")

    write_id_map(out_dir / "Efesto-protein-id-map.tsv", pending_confirmation, final_rows)

    print("[INFO] Writing Efesto-filter-decisions.tsv…")
    try:
        decision_log.write(out_dir / "Efesto-filter-decisions.tsv", final_rows,
                           gene_map, prodigal_to_bakta)
    finally:
        decision_log.close()

    if reference_evidence is not None:
        from efesto._reference_comparison import write_comparison
        try:
            comparison_path = write_comparison(
                reference_evidence, decisions_path=out_dir / "Efesto-filter-decisions.tsv",
                faa_files=faa_files, cat_hmms=cat_hmms, cutoffs=cutoffs,
                tblout_dir=tblout_dir, max_evalue=args.max_evalue,
                zero_cutoff_min_bitscore=args.zero_cutoff_min_bitscore)
        except (OSError, ValueError, KeyError, TypeError) as error:
            sys.exit(f"[ERROR] Development evidence comparison failed: {error}")
        print(f"[INFO] Separate reference/HMM comparison → {comparison_path}")

    print("[INFO] Writing Efesto-heatmap-data.csv…")
    write_heatmap(str(out_dir / "Efesto-heatmap-data.csv"),
                  final_rows, all_genomes, norm_dict)

    bam_map   = {}
    depth_map = {}
    if args.bams:
        bam_map = load_bams_tsv(args.bams)
    elif args.bam:
        for faa in faa_files:
            bam_map[faa.name] = args.bam
            bam_map[faa.stem] = args.bam
    if args.depths:
        depth_map = load_bams_tsv(args.depths)
    elif args.depth:
        for faa in faa_files:
            depth_map[faa.name] = args.depth
            depth_map[faa.stem] = args.depth
    if bam_map or depth_map:
        print("[INFO] Computing coverage…")
        try:
            gc = build_contig_coverage(faa_files, bam_map, depth_map, out_dir)
        except (OSError, ValueError, RuntimeError) as error:
            p.exit(1, f"[ERROR] Coverage: {error}\n")
        if gc:
            print("[INFO] Writing Efesto-coverage-heatmap.csv…")
            write_coverage_heatmap(
                str(out_dir / "Efesto-coverage-heatmap.csv"),
                final_rows, all_genomes, gc,
                norm_coverage=args.norm_coverage,
                contig_lengths=contig_lengths if args.norm_coverage else None)
        else:
            print("[WARN] No coverage data loaded.", file=sys.stderr)

    if not args.keep_tblout:
        shutil.rmtree(tblout_dir, ignore_errors=True)
    else:
        print(f"[INFO] tblout cache at {tblout_dir}/")

    # ── UniOP operon prediction (optional) ────────────────────────────────────
    genome_operon_map = {}
    genome_pair_probs = {}
    genome_uniop_status = {}
    if args.operon_prediction:
        uniop_script = Path(args.uniop_path)
        if uniop_script.is_dir():
            candidate = uniop_script / "src" / "UniOP"
            if candidate.exists():
                print(f"[INFO] --uniop_path is a directory — auto-resolved to {candidate}")
                uniop_script = candidate
            else:
                print(f"[ERROR] --uniop_path '{args.uniop_path}' is a directory and "
                      f"UniOP script not found at {candidate}.\n"
                      f"        Pass the full path to the script, e.g.:\n"
                      f"        --uniop_path {args.uniop_path}/src/UniOP",
                      file=sys.stderr)
                uniop_script = None

        if uniop_script is not None:
            fna_dir_for_uniop = Path(args.fna_dir) if args.fna_dir else None
            print(f"[INFO] Running UniOP on {len(faa_files)} genomes…")
            print(f"       UniOP script: {uniop_script}")
            genome_operon_map, genome_pair_probs, genome_uniop_status = run_uniop(
                faa_files,
                fna_dir          = fna_dir_for_uniop,
                out_dir          = out_dir,
                uniop_path       = str(uniop_script),
                fna_ext          = args.fna_ext if args.fna_dir else "fna",
                prodigal_faa_dir = str(faa_dir) if args.fna_dir else None,
                bakta_gff_dir    = args.bakta_gff_dir,
                return_status    = True,
            )
            if genome_operon_map:
                # Key by (genome, op_id) to prevent cross-genome operon ID collision.
                op_to_hits = defaultdict(list)
                for r in final_rows:
                    op_id = genome_operon_map.get(r["genome"], {}).get(r["orf"])
                    if op_id:
                        op_to_hits[(r["genome"], op_id)].append(r["orf"])
                for r in final_rows:
                    r["uniop_context"] = _uniop_context(
                        r["orf"], r["genome"], genome_operon_map, op_to_hits)

                op_path = out_dir / "Efesto-OperonStructure.tsv"
                print(f"[INFO] Writing {op_path.name}…")
                write_operon_structure(str(op_path), final_rows, genome_operon_map,
                                       prodigal_to_bakta=prodigal_to_bakta)
                ctx_counts = defaultdict(int)
                for r in final_rows:
                    ctx_counts[r.get("uniop_context", "not_in_operon")] += 1
                print(f"       in_operon_with_other_hits : "
                      f"{ctx_counts['in_operon_with_other_hits']}")
                print(f"       singleton_in_operon       : "
                      f"{ctx_counts['singleton_in_operon']}")
                print(f"       not_in_operon             : "
                      f"{ctx_counts['not_in_operon']}")
            else:
                print("[WARN] UniOP produced no predictions — "
                      "see Efesto-run.log for details.", file=sys.stderr)

    bgc_statuses = {}
    if args.bgc_dir:
        bgc_map, bgc_statuses = parse_antismash_gff(args.bgc_dir, faa_files, return_status=True)

    pending_keys = {(r["genome"], r["orf"]) for r in pending_confirmation}
    evidence_mode = "all_results" if args.all_results else "catalog" if args.catalog_mode else "normal"
    searched_models = {stem for models in cat_hmms.values() for stem, _ in models}
    def attach_hit_evidence(row):
        genome = row["genome"]
        row["contig_length_status"] = ("known" if row["contig"] in known_contig_lengths.get(genome, {})
                                       else "lower_bound" if row.get("contig_len", 0) > 0 else "unavailable")
        row.update(hit_evidence(
            row, coords=genome_coords.get(genome, {}),
            contig_lengths=known_contig_lengths.get(genome, {}),
            confirmation_map=confirmation_map, topology_map=topology_map,
            pending_keys=pending_keys, eggnog_hits=eggnog_hits.get(genome, {}),
            eggnog_status=eggnog_status, foldseek_hits=foldseek_hits.get(genome, {}),
            foldseek_status=foldseek_status, topology_requested=args.topology_check,
            phobius_hits=phobius_hits.get(genome, {}),
            phobius_status=phobius_status if scoped_id(genome, row["orf"]) in phobius_queries else ("not_queried" if args.topology_check else "not_requested"),
            bgc_regions=bgc_map.get(genome, []),
            bgc_status=bgc_statuses.get(genome, "input_unavailable") if args.bgc_dir else "not_requested",
            uniop_status=genome_uniop_status.get(genome, "unavailable") if args.operon_prediction else "not_requested",
            operon_map=genome_operon_map.get(genome, {})))

    def context_records():
        for _, group in groupby(final_rows, key=lambda r: r["cluster_id"]):
            group = list(group)
            genome = group[0]["genome"]
            coords = genome_coords.get(genome, {})
            lengths = contig_lengths.get(genome, {})
            for row in group:
                attach_hit_evidence(row)
            min_length = min((lengths.get(r["contig"], 0) for r in group
                              if lengths.get(r["contig"], 0) > 0), default=0)
            yield from context_evidence(
                group, _active_rules, report_all_pats, mode=evidence_mode, coords=coords,
                relaxed=args.relaxed_operons and 0 < min_length < args.relaxed_threshold,
                json_mode=json_mode, available_models=searched_models,
                configuration_version=context_version)

    write_context_evidence(out_dir / "Efesto-context-evidence.tsv", context_records())
    retained_by_key = {(r["genome"], r["orf"]): r for r in final_rows}
    def candidate_records():
        for candidate in pending_confirmation:
            key = (candidate["genome"], candidate["orf"])
            row = dict(retained_by_key.get(key, candidate))
            row["gene_name"] = gene_map.get(row["hmm_stem"], row["hmm_stem"])
            row["sequence"] = seq_dict.get(row["genome"], {}).get(row["orf"], "")
            row["heme_motifs"] = count_heme(row["sequence"])
            row["retention_mode"] = "eggnog_rescue" if key in retained_by_key else "not_retained"
            attach_hit_evidence(row)
            yield row
    write_long_format(out_dir / "Efesto-confirmation-candidates.tsv", candidate_records())
    write_uniop_pair_evidence(out_dir / "Efesto-UniOP-pair-evidence.tsv",
                             final_rows, genome_pair_probs)

    for path, fn in [(out_dir / "Efesto-summary.csv", write_summary),
                     (out_dir / "Efesto-geneSummary-clusters.csv", write_gene_summary)]:
        print(f"[INFO] Writing {path.name}…")
        fn(str(path), final_rows)

    # Write long-format after UniOP so uniop_context column is included when available
    long_path = out_dir / "Efesto-results-long.tsv"
    print(f"[INFO] Writing {long_path.name}…")
    write_long_format(str(long_path), final_rows)

    # ── GFF3 output ──────────────────────────────────────────────────────────
    if genome_coords:
        gff3_path = out_dir / "Efesto-hits.gff3"
        print(f"[INFO] Writing {gff3_path.name}…")
        n_gff = write_gff3(str(gff3_path), final_rows, genome_coords)
        print(f"       {n_gff} features written "
              f"({len(final_rows) - n_gff} skipped — no coordinate data)")
    else:
        print("[INFO] GFF3 output skipped: no coordinate data "
              "(requires --fna_dir or --gff_dir)")

    # ── Sequence FASTA outputs ────────────────────────────────────────────────
    faa_out = out_dir / "Efesto-hits.faa"
    print(f"[INFO] Writing {faa_out.name}…")
    n_faa = write_hit_faa(str(faa_out), final_rows)
    print(f"       {n_faa} protein sequences written")

    if args.fna_dir and genome_coords:
        fna_out = out_dir / "Efesto-hits.fna"
        print(f"[INFO] Writing {fna_out.name}…")
        n_fna = write_hit_fna(str(fna_out), final_rows, genome_coords,
                              args.fna_dir, fna_ext=args.fna_ext)
        print(f"       {n_fna} nucleotide sequences written"
              + (f" ({n_faa - n_fna} skipped — contig not in FNA)"
                 if n_fna < n_faa else ""))
    elif genome_coords and not args.fna_dir:
        print("[INFO] Nucleotide FASTA skipped: requires --fna_dir "
              "(GFF coordinates available but source FNA not provided)")

    # ── Summary statistics ────────────────────────────────────────────────────
    _runtime = time.time() - _run_start
    stats_path = out_dir / "Efesto-summary-stats.tsv"
    print(f"[INFO] Writing {stats_path.name}…")
    write_summary_stats(str(stats_path), final_rows,
                        [f.name for f in faa_files],
                        genome_coords=genome_coords,
                        runtime_s=_runtime)

    # ── Anvi'o functions output (optional) ───────────────────────────────────
    if args.anvio:
        anvio_path = out_dir / "Efesto-anvio-functions.tsv"
        print(f"[INFO] Writing {anvio_path.name}…")
        write_anvio_functions(str(anvio_path), final_rows,
                              prodigal_to_bakta=prodigal_to_bakta)
        id_note = ("Bakta gene IDs" if prodigal_to_bakta
                   else "Prodigal ORF names — map to int IDs before import")
        print(f"       gene_callers_id: {id_note}")
        print(f"       Import with: anvi-import-functions -c CONTIGS.db "
              f"-i {anvio_path.name} -p Efesto")

        misc_path = out_dir / "Efesto-anvio-gene-evidence.tsv"
        print(f"[INFO] Writing {misc_path.name}…")
        write_anvio_misc_data(str(misc_path), final_rows,
                              prodigal_to_bakta=prodigal_to_bakta)
        print(f"       Import with: anvi-import-misc-data -c CONTIGS.db "
              f"--target-data-table genes {misc_path.name}")

    # ── Write run log ─────────────────────────────────────────────────────────
    log_path = out_dir / "Efesto-run.log"
    cc2 = defaultdict(int)
    for r in final_rows:
        cc2[r["cat"]] += 1
    with open(log_path, "w") as lf:
        lf.write("Efesto run log\n")
        lf.write(f"Version       : {__version__}\n")
        lf.write(f"Output schema : {OUTPUT_SCHEMA}\n")
        lf.write(f"Decision schema: {DECISION_SCHEMA}\n")
        lf.write(f"Date          : "
                 f"{datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
        lf.write(f"Command       : {' '.join(sys.argv)}\n")
        lf.write(f"Output dir    : {out_dir}\n")
        lf.write(f"Genomes input : {len(faa_files)}\n")
        lf.write(f"Genomes hit   : {len({r['genome'] for r in final_rows})}\n")
        lf.write(f"Total ORFs    : {len(final_rows)}\n")
        lf.write(
            f"Bakta mapping : "
            f"{'yes (' + str(sum(len(v) for v in prodigal_to_bakta.values())) + ' ORFs mapped)' if prodigal_to_bakta else 'no'}\n")
        lf.write(
            f"UniOP         : "
            f"{'yes (' + str(len(genome_operon_map)) + ' genomes)' if genome_operon_map else 'no/failed'}\n")
        if reference_evidence is not None:
            lf.write(f"Dev references: {reference_evidence} (separate evidence)\n")
        lf.write("\nHits per category:\n")
        for cat, n in sorted(cc2.items()):
            lf.write(f"  {n:5d}  {cat}\n")
    print(f"[INFO] Run log → {log_path}")

    n_hit = len({r["genome"] for r in final_rows})
    cc    = defaultdict(int)
    for r in final_rows:
        cc[r["cat"]] += 1
    print(f"\n{'─' * 60}\n  Efesto  —  run complete")
    print(f"  {len(final_rows)} ORFs in {n_hit}/{len(faa_files)} genomes")
    print(f"\n  Hits per category:")
    for cat, n in sorted(cc.items()):
        print(f"    {n:5d}  {cat}")
    print(f"\n  Outputs  →  {out_dir}/\n{'─' * 60}")


if __name__ == "__main__":
    main()
