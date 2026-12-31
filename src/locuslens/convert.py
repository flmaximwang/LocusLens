from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any, Mapping, Sequence

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

_DNA_RE = re.compile(r"^[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+$")

INPUT_EXTENSION_FORMATS: dict[str, str] = {
    ".gb": "genbank",
    ".gbk": "genbank",
    ".genbank": "genbank",
    ".fa": "fasta",
    ".fasta": "fasta",
    ".fna": "fasta",
    ".fas": "fasta",
    ".dna": "snapgene",
    ".txt": "txt",
}

OUTPUT_EXTENSION_FORMATS: dict[str, str] = {
    ".gb": "genbank",
    ".gbk": "genbank",
    ".genbank": "genbank",
    ".fa": "fasta",
    ".fasta": "fasta",
    ".fna": "fasta",
    ".txt": "txt",
}

SUPPORTED_INPUT_EXTENSIONS: tuple[str, ...] = tuple(INPUT_EXTENSION_FORMATS.keys())
SUPPORTED_OUTPUT_EXTENSIONS: tuple[str, ...] = tuple(OUTPUT_EXTENSION_FORMATS.keys())

_UNKNOWN_RECORD_VALUES = {"", "<unknown name>", "<unknown id>", "<unknown description>"}


class UnsupportedFormatError(ValueError):
    """Raised when an input or output file extension/format is unsupported."""


def _biopython_supports_snapgene_write() -> bool:
    return "snapgene" in getattr(SeqIO, "_FormatToWriter", {})


def _clean_record_name(*candidates: str | None, fallback: str) -> str:
    for value in candidates:
        if value is not None:
            text = str(value).strip()
            if text and text not in _UNKNOWN_RECORD_VALUES:
                return text
    return fallback


def _try_existing_file(seq_or_path: str | Path) -> Path | None:
    if isinstance(seq_or_path, Path):
        return seq_or_path
    try:
        candidate = Path(seq_or_path)
        if candidate.exists():
            return candidate
    except OSError:
        return None
    return None


def _sniff_content_format(path: Path) -> str | None:
    """Detect SnapGene, GenBank, FASTA, or plain DNA from file contents."""
    raw_bytes = path.read_bytes()
    if not raw_bytes:
        return None
    # SnapGene binary format starts with cookie packet (0x09) + 4-byte length + b"SnapGene".
    if len(raw_bytes) >= 13 and raw_bytes[0] == 0x09 and raw_bytes[5:13] == b"SnapGene":
        return "snapgene"
    try:
        text = raw_bytes.decode("utf-8-sig")
    except UnicodeDecodeError:
        return None
    stripped = text.lstrip()
    if not stripped:
        return None
    if stripped.startswith(("LOCUS ", "LOCUS\t")):
        return "genbank"
    if stripped.startswith(">"):
        return "fasta"
    cleaned = re.sub(r"\s+", "", stripped)
    if cleaned and _DNA_RE.match(cleaned):
        return "txt"
    return None


def _detect_output_format(out_path: str | Path) -> str:
    path = Path(out_path)
    suffix = path.suffix.lower()
    supported = ", ".join(SUPPORTED_OUTPUT_EXTENSIONS)
    if not suffix:
        raise UnsupportedFormatError(
            f"Output path {path} has no file extension; cannot determine output format. "
            f"Supported output extensions: {supported}."
        )
    if suffix == ".dna":
        if _biopython_supports_snapgene_write():
            return "snapgene"
        raise UnsupportedFormatError(
            "SnapGene (.dna) output is not supported because BioPython cannot write SnapGene files "
            f"(only reading .dna is supported). Supported output extensions: {supported}."
        )
    fmt = OUTPUT_EXTENSION_FORMATS.get(suffix)
    if fmt is None:
        raise UnsupportedFormatError(
            f"Unsupported output extension {suffix!r} for {path}. "
            f"Supported output extensions: {supported}."
        )
    return fmt


def _coerce_strand(value: Any) -> int | None:
    if value is None or value == 0 or value == "0":
        return None
    if value in (1, "+", "+1", "1", "forward", "fwd"):
        return 1
    if value in (-1, "-", "-1", "reverse", "rev"):
        return -1
    raise ValueError(f"Unrecognized strand value: {value!r}")


def _load_features_spec(features: str | Path | Sequence[Mapping[str, Any]] | None) -> list[Mapping[str, Any]]:
    if features is None:
        return []
    if isinstance(features, (str, Path)):
        fpath = Path(features)
        text = fpath.read_text(encoding="utf-8")
        if fpath.suffix.lower() in {".yml", ".yaml"}:
            try:
                import yaml
            except ImportError as exc:
                raise RuntimeError(
                    "PyYAML is required for YAML feature files; pass JSON or install pyyaml"
                ) from exc
            data = yaml.safe_load(text)
        else:
            data = json.loads(text)
        if isinstance(data, Mapping):
            raw_list = data.get("features", data.get("parts"))
            if raw_list is None:
                raise ValueError(f"Feature file {fpath} must contain a list or a 'features'/'parts' key")
            return list(raw_list)
        if isinstance(data, list):
            return list(data)
        raise ValueError(f"Unsupported feature file structure in {fpath}")
    return list(features)


def _build_seq_feature(entry: Mapping[str, Any], seq_length: int) -> SeqFeature:
    if "start" not in entry or "end" not in entry:
        raise ValueError(f"Feature entry missing 'start' or 'end': {entry!r}")
    start_1 = int(entry["start"])
    end_1 = int(entry["end"])
    if start_1 < 1 or end_1 > seq_length or start_1 > end_1:
        raise ValueError(
            f"Feature coordinates {start_1}..{end_1} out of bounds for sequence length {seq_length}"
        )
    ftype = str(entry.get("type") or entry.get("feature_type") or "misc_feature")
    label = str(entry.get("label") or entry.get("name") or ftype)
    strand = _coerce_strand(entry.get("strand"))

    qualifiers: dict[str, list[str]] = {"label": [label]}
    for key in ("gene", "product", "note", "locus_tag"):
        val = entry.get(key)
        if val is not None and str(val).strip():
            qualifiers[key] = [str(val).strip()]
    color = entry.get("color")
    if color:
        qualifiers["ApEinfo_fwdcolor"] = [str(color)]
        qualifiers["ApEinfo_revcolor"] = [str(color)]
    return SeqFeature(
        location=FeatureLocation(start_1 - 1, end_1, strand=strand),
        type=ftype,
        qualifiers=qualifiers,
    )


def _read_sequence_input(
    seq_or_path: str | Path,
    *,
    name: str | None = None,
    length: int | None = None,
) -> tuple[Seq, str, list[SeqFeature], str]:
    """Read DNA sequence (and optional existing features) from a file or raw DNA string."""
    existing_features: list[SeqFeature] = []
    topology = "circular"
    candidate = _try_existing_file(seq_or_path)

    if candidate is not None:
        if not candidate.exists():
            raise FileNotFoundError(f"Input file not found: {candidate}")
        if candidate.is_dir():
            raise ValueError(f"Input path is a directory, not a sequence file: {candidate}")

        suffix = candidate.suffix.lower()
        supported = ", ".join(SUPPORTED_INPUT_EXTENSIONS)
        if suffix and suffix not in INPUT_EXTENSION_FORMATS:
            raise UnsupportedFormatError(
                f"Unsupported input extension {suffix!r} for {candidate}. "
                f"Supported input extensions: {supported} (or pass a raw DNA string)."
            )

        content_fmt = _sniff_content_format(candidate)
        if not suffix:
            if content_fmt is None:
                raise UnsupportedFormatError(
                    f"Cannot detect input format for extensionless file {candidate}. "
                    f"Supported input extensions: {supported} (or pass a raw DNA string)."
                )
            fmt = content_fmt
        else:
            ext_fmt = INPUT_EXTENSION_FORMATS[suffix]
            if content_fmt in {"genbank", "fasta", "snapgene"}:
                fmt = content_fmt
            elif content_fmt == "txt" and ext_fmt == "fasta":
                fmt = "txt"
            else:
                fmt = ext_fmt

        if fmt == "genbank":
            record = SeqIO.read(str(candidate), "genbank")
            seq = record.seq
            rec_name = _clean_record_name(name, record.name, record.id, fallback=candidate.stem)
            existing_features = list(record.features)
            topology = str(record.annotations.get("topology", "circular"))
        elif fmt == "fasta":
            record = SeqIO.read(str(candidate), "fasta")
            seq = record.seq
            rec_name = _clean_record_name(name, record.id, record.name, fallback=candidate.stem)
        elif fmt == "snapgene":
            record = SeqIO.read(str(candidate), "snapgene")
            seq = record.seq
            rec_name = _clean_record_name(name, record.name, record.id, fallback=candidate.stem)
            existing_features = list(record.features)
            topology = str(record.annotations.get("topology", "circular"))
        else:
            raw_text = candidate.read_text(encoding="utf-8-sig")
            cleaned = re.sub(r"\s+", "", raw_text)
            if not cleaned or not _DNA_RE.match(cleaned):
                raise ValueError(f"File {candidate} does not contain a valid plain DNA sequence.")
            seq = Seq(cleaned.upper())
            rec_name = _clean_record_name(name, fallback=candidate.stem)
    else:
        raw_str = str(seq_or_path)
        raw = re.sub(r"\s+", "", raw_str).upper()
        if raw and _DNA_RE.match(raw):
            seq = Seq(raw)
            rec_name = _clean_record_name(name, fallback="sequence")
        else:
            try:
                suffix = Path(raw_str).suffix.lower()
            except OSError:
                suffix = ""
            if suffix and suffix not in INPUT_EXTENSION_FORMATS:
                supported = ", ".join(SUPPORTED_INPUT_EXTENSIONS)
                raise UnsupportedFormatError(
                    f"Unsupported input extension {suffix!r} for {raw_str!r} (and file does not exist). "
                    f"Supported input extensions: {supported} (or pass a raw DNA string)."
                )
            if suffix or "/" in raw_str or "\\" in raw_str:
                raise FileNotFoundError(f"Input file not found: {raw_str}")
            raise ValueError("Input must be an existing sequence file or a valid raw DNA string.")

    if length is not None:
        if length <= 0:
            raise ValueError(f"length must be positive, got {length}")
        if len(seq) < length:
            seq = seq + Seq("N" * (length - len(seq)))
        elif len(seq) > length:
            seq = seq[:length]

    return seq, rec_name, existing_features, topology


def _build_genbank_record(
    seq: Seq,
    rec_name: str,
    existing_features: Sequence[SeqFeature],
    *,
    circular: bool = True,
    features: str | Path | Sequence[Mapping[str, Any]] | None = None,
) -> SeqRecord:
    seq_len = len(seq)
    # Locus names in GenBank are capped cleanly at 16 chars by BioPython; keep id/accession full.
    locus_name = re.sub(r"\s+", "_", rec_name)[:16] or "sequence"

    all_features = [
        feat
        for feat in existing_features
        if feat.type.lower() != "source"
        and feat.location is not None
        and int(feat.location.start) >= 0
        and int(feat.location.end) <= seq_len
    ]
    all_features.append(
        SeqFeature(
            location=FeatureLocation(0, seq_len, strand=1),
            type="source",
            qualifiers={"mol_type": ["other DNA"]},
        )
    )
    for entry in _load_features_spec(features):
        all_features.append(_build_seq_feature(entry, seq_len))

    return SeqRecord(
        seq.upper(),
        id=rec_name,
        name=locus_name,
        description=f"{rec_name} ({'circular' if circular else 'linear'}, {seq_len} bp)",
        annotations={
            "molecule_type": "DNA",
            "topology": "circular" if circular else "linear",
        },
        features=all_features,
    )


def dna_to_genbank(
    seq_or_path: str | Path,
    out: str | Path,
    *,
    circular: bool = True,
    name: str | None = None,
    features: str | Path | Sequence[Mapping[str, Any]] | None = None,
    length: int | None = None,
) -> Path:
    """Convert a FASTA, SnapGene ``.dna``, GenBank, plain-text file, or raw DNA string to GenBank.

    Optional ``features`` (JSON/YAML file or list of mappings with 1-based inclusive
    ``start``/``end``, ``label``, ``type``, and ``strand``) are written as GenBank features.
    """
    seq, rec_name, existing_features, _ = _read_sequence_input(
        seq_or_path, name=name, length=length
    )
    record = _build_genbank_record(
        seq,
        rec_name,
        existing_features,
        circular=circular,
        features=features,
    )
    out_path = Path(out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(record, str(out_path), "genbank")
    return out_path


def convert(
    in_path: str | Path,
    out_path: str | Path,
    *,
    circular: bool = True,
    name: str | None = None,
    features: str | Path | Sequence[Mapping[str, Any]] | None = None,
    length: int | None = None,
) -> Path:
    """Convert a DNA sequence file (or raw DNA string) to another format based on file extensions.

    Supported input extensions: ``.gb``, ``.gbk``, ``.genbank``, ``.fa``, ``.fasta``,
    ``.fna``, ``.fas``, ``.dna`` (SnapGene), ``.txt`` (plain DNA), or a raw DNA string.
    Supported output extensions: ``.gb``, ``.gbk``, ``.genbank``, ``.fa``, ``.fasta``,
    ``.fna``, ``.txt``.
    """
    out_fmt = _detect_output_format(out_path)
    seq, rec_name, existing_features, _ = _read_sequence_input(
        in_path, name=name, length=length
    )
    dest = Path(out_path)
    dest.parent.mkdir(parents=True, exist_ok=True)

    if out_fmt == "genbank":
        record = _build_genbank_record(
            seq,
            rec_name,
            existing_features,
            circular=circular,
            features=features,
        )
        SeqIO.write(record, str(dest), "genbank")
    elif out_fmt == "fasta":
        fasta_id = re.sub(r"\s+", "_", rec_name) or "sequence"
        record = SeqRecord(seq.upper(), id=fasta_id, description="")
        SeqIO.write(record, str(dest), "fasta")
    elif out_fmt == "txt":
        dest.write_text(f"{str(seq).upper()}\n", encoding="utf-8")
    elif out_fmt == "snapgene":
        record = _build_genbank_record(
            seq,
            rec_name,
            existing_features,
            circular=circular,
            features=features,
        )
        SeqIO.write(record, str(dest), "snapgene")
    else:  # pragma: no cover - defensive
        raise UnsupportedFormatError(f"Unsupported output format: {out_fmt!r}")

    return dest
