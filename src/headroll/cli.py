from __future__ import annotations

import argparse
from pathlib import Path
from typing import Sequence

from .config import DEFAULT_PLOTS_DIR, PlotOptions
from .model import HeadModelParams, save_model_mat_files
from .model_fit import run_model_fit_analysis
from .plots import run_selected_plots, write_bode_stats
from .revision_analysis import DEFAULT_ANALYSIS_DIR, run_revision_analysis


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="headroll")
    subparsers = parser.add_subparsers(dest="command")

    plots = subparsers.add_parser("plots", help="Regenerate manuscript plots from mat/*.mat")
    plots.add_argument(
        "--only",
        choices=["all", "chirp", "cycles", "slipspeed", "bode", "stats"],
        action="append",
        default=None,
        help="Limit output to one plot family. Repeat to select several.",
    )
    plots.add_argument(
        "--output",
        type=Path,
        default=DEFAULT_PLOTS_DIR,
        help="Directory for generated png/pdf plots.",
    )
    plots.add_argument(
        "--no-stats",
        action="store_true",
        help="Skip bode stats tables when generating bode/all plots.",
    )

    stats = subparsers.add_parser("stats", help="Write bode statistics tables only")
    stats.add_argument(
        "--output",
        type=Path,
        default=DEFAULT_PLOTS_DIR,
        help="Directory for generated stats tables.",
    )

    model = subparsers.add_parser("model", help="Regenerate passive model .mat files")
    model.add_argument(
        "--output",
        type=Path,
        default=None,
        help="Directory for DATA_model_*.mat outputs. Defaults to mat/.",
    )

    analysis = subparsers.add_parser(
        "analysis",
        help="Write revision analysis tables under plots/analysis/",
    )
    analysis.add_argument(
        "--output",
        type=Path,
        default=DEFAULT_ANALYSIS_DIR,
        help="Directory for generated revision analysis CSV tables.",
    )
    analysis.add_argument(
        "--model-bootstrap",
        type=int,
        default=200,
        help="Bootstrap resamples for passive-model fit uncertainty.",
    )
    analysis.add_argument(
        "--skip-model-fit",
        action="store_true",
        help="Write data-analysis tables only, without model-fit tables.",
    )

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command is None:
        args = parser.parse_args(["plots"])

    options = PlotOptions()
    if args.command == "plots":
        selected = args.only or ["all"]
        paths = run_selected_plots(
            selected,
            output_dir=args.output,
            options=options,
            include_stats=not args.no_stats,
        )
        print(f"Wrote {len(paths)} files to {Path(args.output).resolve()}")
        return 0

    if args.command == "stats":
        paths = write_bode_stats(output_dir=args.output, options=options)
        print(f"Wrote {len(paths)} stats files to {Path(args.output).resolve()}")
        return 0

    if args.command == "model":
        output = args.output
        paths = save_model_mat_files(output_dir=output) if output else save_model_mat_files()
        print("Wrote model files:")
        for path in paths:
            print(path)
        return 0

    if args.command == "analysis":
        paths = run_revision_analysis(output_dir=args.output)
        if not args.skip_model_fit:
            paths.extend(
                run_model_fit_analysis(
                    output_dir=args.output,
                    n_bootstrap=args.model_bootstrap,
                )
            )
        print(f"Wrote {len(paths)} analysis files to {Path(args.output).resolve()}")
        return 0

    parser.error(f"Unknown command: {args.command}")
    return 2
