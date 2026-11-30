# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Efesto contributors.
"""Run the bundled R heatmap renderer without re-running annotation."""
import argparse
from pathlib import Path
import shutil
import subprocess


def plotting_script():
    package = Path(__file__).resolve().parent
    for script in (package.parent.parent / "scripts" / "plot_heatmap.R",
                   package / "data" / "scripts" / "plot_heatmap.R"):
        if script.is_file():
            return script
    raise FileNotFoundError("Bundled heatmap script is missing; reinstall Efesto")


def positive_float(value):
    import math
    number = float(value)
    if not math.isfinite(number) or number <= 0:
        raise argparse.ArgumentTypeError("must be a finite positive number")
    return number


def nonnegative_float(value):
    import math
    number = float(value)
    if not math.isfinite(number) or number < 0:
        raise argparse.ArgumentTypeError("must be a finite nonnegative number")
    return number


def main(argv=None):
    p = argparse.ArgumentParser(prog="efesto plot",
        description="Create heatmaps from Efesto cluster-count and coverage matrices",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--input", required=True, type=Path, help="Efesto result directory or heatmap CSV")
    p.add_argument("--out", type=Path, help="Figure directory; defaults to the input directory")
    p.add_argument("--type", choices=("static", "interactive", "both"), default="both")
    p.add_argument("--format", choices=("pdf", "png", "both"), default="both", help="Static output format")
    p.add_argument("--size", choices=("full", "a4", "half", "auto"), default="full")
    p.add_argument("--orientation", choices=("portrait", "landscape"), default="portrait")
    p.add_argument("--width", type=positive_float, help="Width in inches; overrides page preset")
    p.add_argument("--height", type=positive_float, help="Height in inches; overrides page preset")
    p.add_argument("--font", default="Helvetica")
    p.add_argument("--min_count", type=nonnegative_float, default=0,
                   help="Keep categories with a value greater than this in at least one sample")
    p.add_argument("--no_cluster_rows", action="store_true")
    p.add_argument("--no_cluster_cols", action="store_true")
    p.add_argument("--no_command", action="store_true", help="Omit the run command caption")
    p.add_argument("--run_log", type=Path, help="Explicit Efesto-run.log for captions and units")
    args = p.parse_args(argv)
    if not args.input.exists():
        p.error("Input does not exist: " + str(args.input))
    if args.run_log is not None and not args.run_log.is_file():
        p.error("Run log does not exist: " + str(args.run_log))
    rscript = shutil.which("Rscript")
    if not rscript:
        p.exit(1, "[ERROR] Rscript is required for efesto plot. Install the plotting dependencies described in the documentation.\n")
    try:
        script = plotting_script()
    except FileNotFoundError as error:
        p.exit(1, "[ERROR] " + str(error) + "\n")
    command = [rscript, "--vanilla", str(script)]
    for key, value in vars(args).items():
        if value is None or value is False:
            continue
        command.append("--" + key)
        if value is not True:
            command.append(str(value.resolve() if isinstance(value, Path) else value))
    try:
        result = subprocess.run(command, check=False)
    except OSError as error:
        p.exit(1, "[ERROR] Could not run Rscript: " + str(error) + "\n")
    if result.returncode:
        p.exit(result.returncode if result.returncode > 0 else 1)


if __name__ == "__main__":
    main()
