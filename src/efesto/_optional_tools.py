# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Efesto contributors.
"""Source-only integrations, excluded from wheel and source distributions."""

def add_source_tool_arguments(p):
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
