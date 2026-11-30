# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Efesto contributors.
"""Public CLI and real matrix-rendering regression checks."""
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]


def cli(*args, env=None):
    environment = os.environ.copy()
    environment.pop("EFESTO_DEV_MODE", None)
    environment["PYTHONPATH"] = str(ROOT / "src")
    if env:
        environment.update(env)
    return subprocess.run([sys.executable, "-m", "efesto.cli", *map(str, args)],
                          env=environment, capture_output=True, text=True)


@pytest.mark.parametrize("flag", ["--topology_check", "--phobius_path",
    "--run_struct_confirmation", "--foldseek_db_dir", "--foldseek_path",
    "--prostt5_weights", "--foldseek_gpu"])
def test_source_only_integrations_are_rejected_publicly(tmp_path, flag):
    help_result = cli("--help")
    assert help_result.returncode == 0
    assert flag not in help_result.stdout
    result = cli("--faa_dir", tmp_path, flag, "unused")
    assert result.returncode == 2 and "unrecognized arguments" in result.stderr


def test_plot_help_does_not_require_r():
    result = cli("plot", "--help", env={"PATH": ""})
    assert result.returncode == 0
    assert "efesto plot" in result.stdout and "--input" in result.stdout


def test_plot_reports_missing_r_and_invalid_input(tmp_path):
    missing = cli("plot", "--input", tmp_path / "missing")
    assert missing.returncode == 2 and "Input does not exist" in missing.stderr
    no_r = cli("plot", "--input", tmp_path, env={"PATH": ""})
    assert no_r.returncode == 1 and "Rscript is required" in no_r.stderr


@pytest.mark.parametrize("option,value", [("--width", "0"), ("--height", "nan"),
                                        ("--min_count", "-1")])
def test_plot_rejects_invalid_dimensions_and_threshold(tmp_path, option, value):
    result = cli("plot", "--input", tmp_path, option, value)
    assert result.returncode == 2


def r_packages_available():
    executable = shutil.which("Rscript")
    if not executable:
        return False
    result = subprocess.run([executable, "--vanilla", "-e",
        'quit(status=if(all(vapply(c("pheatmap","optparse"),requireNamespace,logical(1),quietly=TRUE)))0 else 1)'],
        capture_output=True)
    return result.returncode == 0


@pytest.mark.skipif(not r_packages_available(), reason="R heatmap packages required")
@pytest.mark.parametrize("matrix_text,shape", [
    ("X,sampleA,sampleB,zeroSample\nSiderophore-Synthesis,12,2,0\nIron-Reduction,3,0,0\n", "2 categories × 3 genomes"),
    ("X,singleSample\nSiderophore-Synthesis,1\n", "1 categories × 1 genomes"),
])
def test_real_renderer_preserves_zero_samples_and_reports_failures(tmp_path, matrix_text, shape):
    matrix = tmp_path / "Efesto-heatmap-data.csv"
    matrix.write_text(matrix_text)
    (tmp_path / "Efesto-run.log").write_text("Command : efesto --faa_dir proteins --norm\n")
    result = cli("plot", "--input", matrix, "--type", "static", "--format", "pdf", "--size", "auto")
    assert result.returncode == 0, result.stderr
    assert shape in result.stdout
    assert matrix.with_suffix(".pdf").read_bytes().startswith(b"%PDF")
    failed = cli("plot", "--input", matrix, "--type", "static", "--min_count", "9999")
    assert failed.returncode != 0 and "No categories exceed" in failed.stderr
    assert "[DONE]" not in failed.stdout
