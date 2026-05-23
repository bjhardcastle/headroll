from __future__ import annotations

import argparse
from pathlib import Path
from typing import Sequence

from .config import DEFAULT_PLOTS_DIR, PlotOptions
from .model import HeadModelParams, save_model_mat_files
from .plots import run_selected_plots, write_bode_stats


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

    parser.error(f"Unknown command: {args.command}")
    return 2
