from __future__ import annotations

import argparse
import sys
from dataclasses import replace
from pathlib import Path
from typing import Sequence

from .config import load_config
from .convert import dna_to_genbank
from .genbank import features_from_genbank
from .layout import dedupe_features
from .render import render, save_png, save_svg


def build_from_dna_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="locuslens from-dna",
        description="Convert a FASTA, SnapGene .dna, GenBank, plain-text file, or raw DNA sequence to GenBank.",
    )
    parser.add_argument(
        "input",
        help="Path to FASTA/.dna/.gb/text file, or a raw DNA sequence string.",
    )
    parser.add_argument(
        "--out",
        "-o",
        required=True,
        help="Output GenBank (.gb) file path.",
    )
    topo = parser.add_mutually_exclusive_group()
    topo.add_argument(
        "--circular",
        dest="circular",
        action="store_true",
        default=True,
        help="Mark output plasmid as circular (default).",
    )
    topo.add_argument(
        "--linear",
        dest="circular",
        action="store_false",
        help="Mark output sequence as linear.",
    )
    parser.add_argument(
        "--name",
        default=None,
        help="Sequence/locus name for the output GenBank record.",
    )
    parser.add_argument(
        "--features",
        default=None,
        help="Optional JSON/YAML file of features (label, type, start, end, strand).",
    )
    parser.add_argument(
        "--length",
        type=int,
        default=None,
        help="Optional target length (pads with N or truncates if needed).",
    )
    return parser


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
    parser.add_argument(
        "--dedupe",
        default=None,
        help="Override dedupe mode: true, false, overlap, or label.",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args_list = list(sys.argv[1:] if argv is None else argv)
    if args_list and args_list[0] == "from-dna":
        parser = build_from_dna_parser()
        args = parser.parse_args(args_list[1:])
        dna_to_genbank(
            args.input,
            args.out,
            circular=args.circular,
            name=args.name,
            features=args.features,
            length=args.length,
        )
        return 0

    parser = build_parser()
    args = parser.parse_args(args_list)

    gb_path = args.genbank_flag or args.genbank
    if not gb_path:
        parser.error("A GenBank file path is required (positional or via --genbank).")

    features = features_from_genbank(gb_path)
    config = load_config(args.config)
    if args.title is not None:
        config = replace(config, title=args.title)
    if args.dpi is not None:
        config = replace(config, dpi=args.dpi)
    if args.dedupe is not None:
        from .config import _parse_dedupe

        parsed_dedupe = _parse_dedupe(args.dedupe, field_name="--dedupe")
        config = replace(config, dedupe=True if parsed_dedupe is None else parsed_dedupe)

    _, dropped = dedupe_features(
        [f for f in features if not (config.drop_source and f.feature_type.lower() == "source")],
        mode=config.dedupe,
    )
    if dropped > 0:
        print(f"locuslens: deduped {dropped} duplicate feature(s) (mode={config.dedupe})", file=sys.stderr)

    fig = render(features, config)
    save_svg(fig, Path(args.out))
    if args.png:
        save_png(fig, Path(args.png), dpi=config.dpi)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
