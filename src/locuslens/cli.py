from __future__ import annotations

import argparse
from dataclasses import replace
from pathlib import Path
from typing import Sequence

from .config import load_config
from .genbank import features_from_genbank
from .render import render, save_png, save_svg


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="locuslens",
        description="Draw publication-quality linear DNA feature maps with recursive local zoom and sequence display.",
    )
    parser.add_argument(
        "genbank",
        nargs="?",
        help="Path to the input GenBank (.gb/.gbk) file.",
    )
    parser.add_argument(
        "--genbank",
        dest="genbank_flag",
        help="Path to the input GenBank (.gb/.gbk) file (alternative to positional argument).",
    )
    parser.add_argument(
        "--config",
        "-c",
        default=None,
        help="Path to the JSON configuration file.",
    )
    parser.add_argument(
        "--out",
        "-o",
        required=True,
        help="Output SVG file path.",
    )
    parser.add_argument(
        "--png",
        default=None,
        help="Optional output PNG file path.",
    )
    parser.add_argument(
        "--dpi",
        type=int,
        default=None,
        help="PNG export DPI (overrides config value).",
    )
    parser.add_argument(
        "--title",
        default=None,
        help="Override figure title from config.",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    gb_path = args.genbank_flag or args.genbank
    if not gb_path:
        parser.error("A GenBank file path is required (positional or via --genbank).")

    features = features_from_genbank(gb_path)
    config = load_config(args.config)
    if args.title is not None:
        config = replace(config, title=args.title)
    if args.dpi is not None:
        config = replace(config, dpi=args.dpi)

    fig = render(features, config)
    save_svg(fig, Path(args.out))
    if args.png:
        save_png(fig, Path(args.png), dpi=config.dpi)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
