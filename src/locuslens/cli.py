from __future__ import annotations

import argparse
import re
import sys
from dataclasses import replace
from pathlib import Path
from typing import Sequence

from .config import _parse_dedupe, _parse_molecule_type_opt, load_config
from .convert import UnsupportedFormatError, convert
from .genbank import MultiRecordError, features_from_file, load_records
from .layout import dedupe_features
from .render import merge_features_for_record, render, save_png, save_svg


def build_convert_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="locuslens convert",
        description=(
            "Convert between DNA and protein sequence formats (.gb/.gbk/.genbank/.gp/.gpff, "
            ".fa/.fasta/.fna/.fas/.faa/.pep/.prot, .dna SnapGene input, .txt plain sequence, "
            "or a raw sequence string)."
        ),
    )
    parser.add_argument(
        "input",
        help=(
            "Input sequence file (.gb/.gbk/.genbank/.gp/.gpff, .fa/.fasta/.fna/.fas/.faa/.pep/.prot, "
            ".dna, .txt) or raw DNA/protein string."
        ),
    )
    parser.add_argument(
        "output",
        help="Output sequence file (.gb/.gbk/.genbank/.gp/.gpff, .fa/.fasta/.fna/.faa/.pep/.prot, .txt).",
    )
    topo = parser.add_mutually_exclusive_group()
    topo.add_argument(
        "--circular",
        dest="circular",
        action="store_true",
        default=True,
        help="Mark DNA GenBank output as circular (default; ignored for protein records).",
    )
    topo.add_argument(
        "--linear",
        dest="circular",
        action="store_false",
        help="Mark DNA GenBank output as linear.",
    )
    parser.add_argument(
        "--molecule-type",
        choices=("auto", "dna", "protein"),
        default="auto",
        help="Sequence type detection mode: auto (default), dna, or protein.",
    )
    parser.add_argument(
        "--name",
        default=None,
        help="Sequence/locus name for single-record output.",
    )
    parser.add_argument(
        "--features",
        default=None,
        help="Optional JSON/YAML file of features (list or per-record mapping) for GenBank output.",
    )
    parser.add_argument(
        "--length",
        type=int,
        default=None,
        help="Optional target length (pads with N for DNA or X for protein, or truncates).",
    )
    return parser


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="locuslens",
        description=(
            "Draw publication-quality linear DNA and protein feature maps with recursive local zoom "
            "and sequence display."
        ),
        epilog="Subcommand: locuslens convert <in> <out> (run `locuslens convert --help` for format options).",
    )
    parser.add_argument(
        "input",
        nargs="?",
        help=(
            "Path to the input sequence file (.gb/.gbk/.genbank/.gp/.gpff, "
            ".fa/.fasta/.fna/.fas/.faa/.pep/.prot, .dna, .txt)."
        ),
    )
    parser.add_argument(
        "--genbank",
        dest="genbank_flag",
        help="Path to the input sequence/GenBank file (alias for positional input).",
    )
    parser.add_argument(
        "--config",
        "-c",
        default=None,
        help="Path to the JSON configuration file.",
    )
    parser.add_argument(
        "--features",
        default=None,
        help="Optional JSON/YAML feature annotations file (list or per-record mapping).",
    )
    parser.add_argument(
        "--out",
        "-o",
        default=None,
        help="Output SVG file path (for single-record rendering).",
    )
    parser.add_argument(
        "--out-dir",
        default=None,
        help="Output directory for rendering all records (<dir>/<record>.svg).",
    )
    parser.add_argument(
        "--all",
        dest="render_all",
        action="store_true",
        help="Render all records in a multi-record file into --out-dir.",
    )
    parser.add_argument(
        "--record",
        "-r",
        default=None,
        help="Select one record from a multi-record input by ID/name or 1-based index.",
    )
    parser.add_argument(
        "--molecule-type",
        choices=("auto", "dna", "protein"),
        default=None,
        help="Override sequence type detection: auto, dna, or protein.",
    )
    parser.add_argument(
        "--png",
        default=None,
        help="Optional output PNG file path (single-record) or directory (with --all/--out-dir).",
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


def _sanitize_stem(name: str, fallback: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", name.strip()).strip("._")
    return cleaned or fallback


def main(argv: Sequence[str] | None = None) -> int:
    args_list = list(sys.argv[1:] if argv is None else argv)
    if args_list and args_list[0] == "convert":
        parser = build_convert_parser()
        args = parser.parse_args(args_list[1:])
        try:
            convert(
                args.input,
                args.output,
                circular=args.circular,
                name=args.name,
                features=args.features,
                length=args.length,
                molecule_type=args.molecule_type,
            )
        except (UnsupportedFormatError, ValueError, FileNotFoundError, RuntimeError) as exc:
            parser.exit(2, f"locuslens convert: error: {exc}\n")
        return 0

    parser = build_parser()
    args = parser.parse_args(args_list)

    input_path = args.genbank_flag or args.input
    if not input_path:
        parser.error("An input sequence file path is required (positional or via --genbank).")

    if args.record is not None and (args.render_all or args.out_dir is not None):
        parser.error("--record cannot be combined with --all or --out-dir.")

    all_mode = bool(args.render_all or args.out_dir is not None)
    out_dir: Path | None = None
    out_file: Path | None = None

    if all_mode:
        if args.out_dir is not None:
            out_dir = Path(args.out_dir)
        elif args.out is not None:
            candidate_out = Path(args.out)
            if candidate_out.suffix.lower() == ".svg":
                parser.error("--all requires an output directory via --out-dir <dir>, not a single .svg file.")
            out_dir = candidate_out
        else:
            parser.error("--all requires --out-dir <dir>.")
    else:
        if not args.out:
            parser.error("--out/-o is required for single-record rendering (or use --all --out-dir <dir>).")
        out_file = Path(args.out)

    try:
        config = load_config(args.config)
        if args.title is not None:
            config = replace(config, title=args.title)
        if args.dpi is not None:
            config = replace(config, dpi=args.dpi)
        if args.dedupe is not None:
            parsed_dedupe = _parse_dedupe(args.dedupe, field_name="--dedupe")
            config = replace(config, dedupe=True if parsed_dedupe is None else parsed_dedupe)
        if args.molecule_type is not None:
            eff_mol = _parse_molecule_type_opt(args.molecule_type, field_name="--molecule-type")
            config = replace(config, molecule_type=eff_mol)

        if all_mode:
            assert out_dir is not None
            records = load_records(input_path, molecule_type=config.molecule_type)
            out_dir.mkdir(parents=True, exist_ok=True)
            png_dir = Path(args.png) if args.png else None
            if png_dir is not None:
                png_dir.mkdir(parents=True, exist_ok=True)

            used_stems: dict[str, int] = {}
            for idx, rec in enumerate(records, start=1):
                merged = merge_features_for_record(rec, config, extra_features_path=args.features)
                _, dropped = dedupe_features(
                    [f for f in merged if not (config.drop_source and f.feature_type.lower() == "source")],
                    mode=config.dedupe,
                )
                if dropped > 0:
                    print(
                        f"locuslens: {rec.name}: deduped {dropped} duplicate feature(s) (mode={config.dedupe})",
                        file=sys.stderr,
                    )
                base_stem = _sanitize_stem(rec.name, fallback=f"record_{idx}")
                count = used_stems.get(base_stem, 0) + 1
                used_stems[base_stem] = count
                stem = base_stem if count == 1 else f"{base_stem}_{count}"

                fig = render(merged, replace(config, features=(), features_by_record={}))
                save_svg(fig, out_dir / f"{stem}.svg")
                if png_dir is not None:
                    save_png(fig, png_dir / f"{stem}.png", dpi=config.dpi)
            return 0

        assert out_file is not None
        features = features_from_file(
            input_path,
            record=args.record,
            molecule_type=config.molecule_type,
        )
        merged = merge_features_for_record(features, config, extra_features_path=args.features)
        _, dropped = dedupe_features(
            [f for f in merged if not (config.drop_source and f.feature_type.lower() == "source")],
            mode=config.dedupe,
        )
        if dropped > 0:
            print(f"locuslens: deduped {dropped} duplicate feature(s) (mode={config.dedupe})", file=sys.stderr)

        fig = render(merged, replace(config, features=(), features_by_record={}))
        save_svg(fig, out_file)
        if args.png:
            save_png(fig, Path(args.png), dpi=config.dpi)
        return 0
    except (MultiRecordError, UnsupportedFormatError, ValueError, FileNotFoundError, RuntimeError) as exc:
        parser.exit(2, f"locuslens: error: {exc}\n")


if __name__ == "__main__":
    raise SystemExit(main())
