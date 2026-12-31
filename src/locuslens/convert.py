from __future__ import annotations

from dataclasses import dataclass
import json
import re
from pathlib import Path
from typing import Any, Mapping, Sequence

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from .models import normalize_molecule_type

_DNA_RE = re.compile(r"^[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+$")
_PROTEIN_RE = re.compile(r"^[ACDEFGHIKLMNPQRSTVWYBZXJUO*acdefghiklmnpqrstvwybzxjuo]+$")
# Amino-acid symbols that are NOT valid IUPAC DNA base codes.
_PROTEIN_ONLY_CHARS = frozenset("EFILPQJOUXZ*")

INPUT_EXTENSION_FORMATS: dict[str, str] = {
    ".gb": "genbank",
    ".gbk": "genbank",
    ".genbank": "genbank",
    ".gp": "genbank",
    ".gpff": "genbank",
    ".fa": "fasta",
    ".fasta": "fasta",
    ".fna": "fasta",
    ".fas": "fasta",
    ".faa": "fasta",
    ".pep": "fasta",
    ".prot": "fasta",
    ".dna": "snapgene",
    ".txt": "txt",
}

OUTPUT_EXTENSION_FORMATS: dict[str, str] = {
    ".gb": "genbank",
    ".gbk": "genbank",
    ".genbank": "genbank",
    ".gp": "genbank",
    ".gpff": "genbank",
    ".fa": "fasta",
    ".fasta": "fasta",
    ".fna": "fasta",
    ".faa": "fasta",
    ".pep": "fasta",
    ".prot": "fasta",
    ".txt": "txt",
}

PROTEIN_ONLY_EXTENSIONS: frozenset[str] = frozenset({".faa", ".pep", ".prot", ".gp", ".gpff"})
DNA_ONLY_EXTENSIONS: frozenset[str] = frozenset({".fna", ".dna"})

SUPPORTED_INPUT_EXTENSIONS: tuple[str, ...] = tuple(INPUT_EXTENSION_FORMATS.keys())
SUPPORTED_OUTPUT_EXTENSIONS: tuple[str, ...] = tuple(OUTPUT_EXTENSION_FORMATS.keys())

_UNKNOWN_RECORD_VALUES = {"", "<unknown name>", "<unknown id>", "<unknown description>"}


class UnsupportedFormatError(ValueError):
    """Raised when an input or output file extension/format is unsupported."""


@dataclass
class ParsedSequenceRecord:
    """Normalized sequence record loaded from a file or raw string."""

    seq: Seq
    name: str
    description: str
    features: list[SeqFeature]
    topology: str
    molecule_type: str  # "dna" or "protein"


def _biopython_supports_snapgene_write() -> bool:
    return "snapgene" in getattr(SeqIO, "_FormatToWriter", {})


def _normalize_molecule_override(value: str | None) -> str | None:
    if value is None:
        return None
    text = str(value).strip().lower()
    if text in ("", "auto"):
        return None
    return normalize_molecule_type(text)


def _clean_record_name(*candidates: str | None, fallback: str) -> str:
    for value in candidates:
        if value is not None:
            text = str(value).strip()
            if text and text not in _UNKNOWN_RECORD_VALUES:
                return text
    return fallback


def _clean_description(value: str | None, *, rec_name: str = "") -> str:
    if value is None:
        return ""
    text = str(value).strip()
    if text in _UNKNOWN_RECORD_VALUES or text == rec_name:
        return ""
    return text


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
    """Detect SnapGene, GenBank/GenPept, FASTA, or plain sequence from file contents."""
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
    if cleaned and (_DNA_RE.match(cleaned) or _PROTEIN_RE.match(cleaned)):
        return "txt"
    return None


def detect_molecule_type(
    sequences: Sequence[str] | str,
    *,
    extension: str = "",
    annotation_mol_type: str | None = None,
    override: str | None = None,
) -> str:
    """Deterministically detect ``"dna"`` vs ``"protein"`` from override, metadata, extension, and content.

    Rules (in precedence order):
    1. Explicit ``override`` (``"dna"`` or ``"protein"``) always wins and validates alphabet.
    2. Explicit GenBank record metadata (``mol_type="protein"`` or ``molecule_type="protein"``).
    3. Explicit single-type extension (``.faa``/``.pep``/``.prot``/``.gp``/``.gpff`` -> ``"protein"``;
       ``.fna``/``.dna`` -> ``"dna"``).
    4. Sequence content: ``"protein"`` only when at least one unambiguous amino-acid symbol
       outside DNA IUPAC (``E, F, I, L, P, Q, J, O, U, X, Z, *``) is present; otherwise ``"dna"``.
       Short DNA-looking strings are never inferred as protein without an explicit extension or override.
    """
    seq_list = [sequences] if isinstance(sequences, str) else list(sequences)
    cleaned_list = [re.sub(r"\s+", "", s).upper() for s in seq_list]
    if not cleaned_list or any(not s for s in cleaned_list):
        raise ValueError("Sequence cannot be empty.")

    ext = extension.lower()
    explicit = _normalize_molecule_override(override)
    if explicit is not None:
        _validate_sequences_for_type(cleaned_list, explicit)
        return explicit

    if annotation_mol_type is not None:
        ann = annotation_mol_type.strip().lower()
        if ann in ("protein", "prot", "aa", "peptide", "polypeptide"):
            _validate_sequences_for_type(cleaned_list, "protein")
            return "protein"
        if ann in ("dna", "rna", "ss-dna", "ds-dna", "ss-rna", "ds-rna", "mrna"):
            _validate_sequences_for_type(cleaned_list, "dna")
            return "dna"

    if ext in PROTEIN_ONLY_EXTENSIONS:
        _validate_sequences_for_type(cleaned_list, "protein")
        return "protein"

    if ext in DNA_ONLY_EXTENSIONS:
        if any(any(ch in _PROTEIN_ONLY_CHARS for ch in s) for s in cleaned_list):
            raise ValueError(
                f"Input with DNA-only extension {ext!r} contains protein-specific amino-acid residues. "
                "Use a protein extension (.faa, .pep, .prot, .fasta) or pass --molecule-type protein."
            )
        _validate_sequences_for_type(cleaned_list, "dna")
        return "dna"

    for s in cleaned_list:
        if not _PROTEIN_RE.match(s):
            raise ValueError(
                "Input sequence contains invalid characters (expected DNA IUPAC or single-letter amino acids)."
            )

    if any(any(ch in _PROTEIN_ONLY_CHARS for ch in s) for s in cleaned_list):
        return "protein"
    return "dna"


def _validate_sequences_for_type(cleaned_sequences: Sequence[str], mol_type: str) -> None:
    pattern = _PROTEIN_RE if mol_type == "protein" else _DNA_RE
    for seq in cleaned_sequences:
        if not pattern.match(seq):
            if mol_type == "dna":
                raise ValueError(
                    "Sequence contains non-DNA characters; pass --molecule-type protein if this is a protein sequence."
                )
            raise ValueError("Sequence contains invalid amino-acid characters.")


def _genbank_record_mol_type(record: SeqRecord) -> str | None:
    ann_mol = record.annotations.get("molecule_type")
    if isinstance(ann_mol, str) and ann_mol.strip():
        lower = ann_mol.strip().lower()
        if "protein" in lower or lower in ("aa", "peptide"):
            return "protein"
        if "dna" in lower or "rna" in lower:
            return "dna"
    for feat in record.features:
        if feat.type.lower() == "source":
            mol_vals = feat.qualifiers.get("mol_type", [])
            for val in mol_vals:
                v_low = str(val).strip().lower()
                if "protein" in v_low:
                    return "protein"
                if "dna" in v_low or "rna" in v_low:
                    return "dna"
    return None


def _detect_output_format(out_path: str | Path) -> tuple[str, str]:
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
            return "snapgene", suffix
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
    return fmt, suffix


def _coerce_strand(value: Any) -> int | None:
    if value is None or value == 0 or value == "0":
        return None
    if value in (1, "+", "+1", "1", "forward", "fwd"):
        return 1
    if value in (-1, "-", "-1", "reverse", "rev"):
        return -1
    raise ValueError(f"Unrecognized strand value: {value!r}")


def _load_features_data(
    features: str | Path | Sequence[Mapping[str, Any]] | Mapping[str, Sequence[Mapping[str, Any]]] | None,
) -> tuple[list[Mapping[str, Any]], dict[str, list[Mapping[str, Any]]]]:
    """Load feature specs as either a flat list or a per-record mapping."""
    if features is None:
        return [], {}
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
    else:
        data = features

    if isinstance(data, Mapping):
        if "features_by_record" in data and isinstance(data["features_by_record"], Mapping):
            by_rec = {str(k): list(v) for k, v in data["features_by_record"].items()}
            flat = list(data.get("features", ())) if isinstance(data.get("features"), list) else []
            return flat, by_rec
        raw_list = data.get("features", data.get("parts"))
        if isinstance(raw_list, list):
            return list(raw_list), {}
        if isinstance(raw_list, Mapping):
            return [], {str(k): list(v) for k, v in raw_list.items()}
        if data and all(isinstance(v, list) for v in data.values()):
            return [], {str(k): list(v) for k, v in data.items()}
        raise ValueError("Feature mapping must contain a 'features'/'parts' list or map record IDs to feature lists")
    if isinstance(data, Sequence) and not isinstance(data, (str, bytes)):
        return list(data), {}
    raise ValueError(f"Unsupported feature specification structure: {type(data).__name__}")


def _build_seq_feature(entry: Mapping[str, Any], seq_length: int, *, is_protein: bool = False) -> SeqFeature:
    if "start" not in entry or "end" not in entry:
        raise ValueError(f"Feature entry missing 'start' or 'end': {entry!r}")
    start_1 = int(entry["start"])
    end_1 = int(entry["end"])
    if start_1 < 1 or end_1 > seq_length or start_1 > end_1:
        raise ValueError(
            f"Feature coordinates {start_1}..{end_1} out of bounds for sequence length {seq_length}"
        )
    ftype = str(entry.get("type") or entry.get("feature_type") or ("Region" if is_protein else "misc_feature"))
    label = str(entry.get("label") or entry.get("name") or ftype)
    strand = None if is_protein and entry.get("strand") is None else _coerce_strand(entry.get("strand"))

    qualifiers: dict[str, list[str]] = {"label": [label]}
    for key in ("gene", "product", "note", "locus_tag", "region_name", "site_type", "bond_type"):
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


def _apply_length(seq: Seq, length: int | None, *, mol_type: str) -> Seq:
    if length is None:
        return seq
    if length <= 0:
        raise ValueError(f"length must be positive, got {length}")
    pad_char = "X" if mol_type == "protein" else "N"
    if len(seq) < length:
        return seq + Seq(pad_char * (length - len(seq)))
    if len(seq) > length:
        return seq[:length]
    return seq


def read_sequence_records(
    seq_or_path: str | Path,
    *,
    name: str | None = None,
    length: int | None = None,
    molecule_type: str | None = None,
) -> list[ParsedSequenceRecord]:
    """Read one or more DNA/protein sequence records from a file or raw sequence string."""
    override = _normalize_molecule_override(molecule_type)
    candidate = _try_existing_file(seq_or_path)
    records: list[ParsedSequenceRecord] = []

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
                f"Supported input extensions: {supported} (or pass a raw sequence string)."
            )

        content_fmt = _sniff_content_format(candidate)
        if not suffix:
            if content_fmt is None:
                raise UnsupportedFormatError(
                    f"Cannot detect input format for extensionless file {candidate}. "
                    f"Supported input extensions: {supported} (or pass a raw sequence string)."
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
            raw_records = list(SeqIO.parse(str(candidate), "genbank"))
            if not raw_records:
                raise ValueError(f"No GenBank records found in {candidate}")
            for idx, rec in enumerate(raw_records):
                seq_str = str(rec.seq).upper()
                mol_type = detect_molecule_type(
                    seq_str,
                    extension=suffix,
                    annotation_mol_type=_genbank_record_mol_type(rec),
                    override=override,
                )
                fallback = candidate.stem if len(raw_records) == 1 else f"{candidate.stem}_{idx + 1}"
                rec_name = _clean_record_name(
                    name if len(raw_records) == 1 else None,
                    rec.name,
                    rec.id,
                    fallback=fallback,
                )
                topo_default = "linear" if mol_type == "protein" else "circular"
                records.append(
                    ParsedSequenceRecord(
                        seq=_apply_length(Seq(seq_str), length, mol_type=mol_type),
                        name=rec_name,
                        description=_clean_description(rec.description, rec_name=rec_name),
                        features=list(rec.features),
                        topology=str(rec.annotations.get("topology", topo_default)),
                        molecule_type=mol_type,
                    )
                )
        elif fmt == "fasta":
            raw_records = list(SeqIO.parse(str(candidate), "fasta"))
            if not raw_records:
                raise ValueError(f"No FASTA records found in {candidate}")
            all_seqs = [str(rec.seq).upper() for rec in raw_records]
            file_mol_type = detect_molecule_type(all_seqs, extension=suffix, override=override)
            for idx, rec in enumerate(raw_records):
                seq_str = str(rec.seq).upper()
                fallback = candidate.stem if len(raw_records) == 1 else f"{candidate.stem}_{idx + 1}"
                rec_name = _clean_record_name(
                    name if len(raw_records) == 1 else None,
                    rec.id,
                    rec.name,
                    fallback=fallback,
                )
                desc = _clean_description(rec.description, rec_name=rec_name)
                if desc.startswith(rec_name + " "):
                    desc = desc[len(rec_name) :].strip()
                records.append(
                    ParsedSequenceRecord(
                        seq=_apply_length(Seq(seq_str), length, mol_type=file_mol_type),
                        name=rec_name,
                        description=desc,
                        features=[],
                        topology="linear" if file_mol_type == "protein" else "circular",
                        molecule_type=file_mol_type,
                    )
                )
        elif fmt == "snapgene":
            rec = SeqIO.read(str(candidate), "snapgene")
            seq_str = str(rec.seq).upper()
            mol_type = detect_molecule_type(seq_str, extension=suffix, override=override)
            rec_name = _clean_record_name(name, rec.name, rec.id, fallback=candidate.stem)
            records.append(
                ParsedSequenceRecord(
                    seq=_apply_length(Seq(seq_str), length, mol_type=mol_type),
                    name=rec_name,
                    description=_clean_description(rec.description, rec_name=rec_name),
                    features=list(rec.features),
                    topology=str(rec.annotations.get("topology", "circular")),
                    molecule_type=mol_type,
                )
            )
        else:
            raw_text = candidate.read_text(encoding="utf-8-sig")
            cleaned = re.sub(r"\s+", "", raw_text).upper()
            if not cleaned or not (_DNA_RE.match(cleaned) or _PROTEIN_RE.match(cleaned)):
                raise ValueError(f"File {candidate} does not contain a valid DNA or protein sequence.")
            mol_type = detect_molecule_type(cleaned, extension=suffix, override=override)
            rec_name = _clean_record_name(name, fallback=candidate.stem)
            records.append(
                ParsedSequenceRecord(
                    seq=_apply_length(Seq(cleaned), length, mol_type=mol_type),
                    name=rec_name,
                    description="",
                    features=[],
                    topology="linear" if mol_type == "protein" else "circular",
                    molecule_type=mol_type,
                )
            )
    else:
        raw_str = str(seq_or_path)
        cleaned = re.sub(r"\s+", "", raw_str).upper()
        looks_like_path = ("/" in raw_str or "\\" in raw_str or "." in raw_str)
        if not looks_like_path and cleaned and (_DNA_RE.match(cleaned) or _PROTEIN_RE.match(cleaned)):
            mol_type = detect_molecule_type(cleaned, override=override)
            rec_name = _clean_record_name(name, fallback="sequence")
            records.append(
                ParsedSequenceRecord(
                    seq=_apply_length(Seq(cleaned), length, mol_type=mol_type),
                    name=rec_name,
                    description="",
                    features=[],
                    topology="linear" if mol_type == "protein" else "circular",
                    molecule_type=mol_type,
                )
            )
        else:
            try:
                suffix = Path(raw_str).suffix.lower()
            except OSError:
                suffix = ""
            if suffix and suffix not in INPUT_EXTENSION_FORMATS:
                supported = ", ".join(SUPPORTED_INPUT_EXTENSIONS)
                raise UnsupportedFormatError(
                    f"Unsupported input extension {suffix!r} for {raw_str!r} (and file does not exist). "
                    f"Supported input extensions: {supported} (or pass a raw sequence string)."
                )
            if suffix or "/" in raw_str or "\\" in raw_str:
                raise FileNotFoundError(f"Input file not found: {raw_str}")
            raise ValueError("Input must be an existing sequence file or a valid raw DNA/protein string.")

    if name is not None and len(records) > 1:
        raise ValueError("--name cannot be used when input contains multiple records.")

    return records


def _build_genbank_record(
    rec: ParsedSequenceRecord,
    *,
    circular: bool = True,
    extra_features: Sequence[Mapping[str, Any]] = (),
) -> SeqRecord:
    seq_len = len(rec.seq)
    is_protein = rec.molecule_type == "protein"
    # Locus names in GenBank are capped cleanly at 16 chars by BioPython; keep id/accession full.
    locus_name = re.sub(r"\s+", "_", rec.name)[:16] or "sequence"

    all_features = [
        feat
        for feat in rec.features
        if feat.type.lower() != "source"
        and feat.location is not None
        and int(feat.location.start) >= 0
        and int(feat.location.end) <= seq_len
    ]
    if is_protein:
        all_features.insert(
            0,
            SeqFeature(
                location=FeatureLocation(0, seq_len),
                type="source",
                qualifiers={"mol_type": ["protein"]},
            ),
        )
        annotations = {
            "molecule_type": "protein",
            "topology": "linear",
        }
        default_desc = f"{rec.name} (protein, {seq_len} aa)"
    else:
        all_features.append(
            SeqFeature(
                location=FeatureLocation(0, seq_len, strand=1),
                type="source",
                qualifiers={"mol_type": ["other DNA"]},
            )
        )
        annotations = {
            "molecule_type": "DNA",
            "topology": "circular" if circular else "linear",
        }
        default_desc = f"{rec.name} ({'circular' if circular else 'linear'}, {seq_len} bp)"

    for entry in extra_features:
        all_features.append(_build_seq_feature(entry, seq_len, is_protein=is_protein))

    return SeqRecord(
        rec.seq.upper(),
        id=rec.name,
        name=locus_name,
        description=rec.description or default_desc,
        annotations=annotations,
        features=all_features,
    )


def _match_record_features(
    rec_name: str,
    flat_features: Sequence[Mapping[str, Any]],
    by_record: Mapping[str, Sequence[Mapping[str, Any]]],
    *,
    multi_record: bool,
) -> list[Mapping[str, Any]]:
    matched: list[Mapping[str, Any]] = []
    if flat_features:
        if multi_record:
            raise ValueError(
                "A flat feature list cannot be applied to multi-record input; "
                "use a mapping keyed by record ID/name (e.g. {'REC1': [...]}) instead."
            )
        matched.extend(flat_features)
    if by_record:
        if rec_name in by_record:
            matched.extend(by_record[rec_name])
        else:
            low = rec_name.lower()
            for key, entries in by_record.items():
                if key.lower() == low:
                    matched.extend(entries)
                    break
    return matched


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
    parsed = read_sequence_records(seq_or_path, name=name, length=length, molecule_type="dna")
    flat_feats, by_rec = _load_features_data(features)
    multi = len(parsed) > 1
    out_records = [
        _build_genbank_record(
            rec,
            circular=circular,
            extra_features=_match_record_features(rec.name, flat_feats, by_rec, multi_record=multi),
        )
        for rec in parsed
    ]
    out_path = Path(out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(out_records, str(out_path), "genbank")
    return out_path


def convert(
    in_path: str | Path,
    out_path: str | Path,
    *,
    circular: bool = True,
    name: str | None = None,
    features: str | Path | Sequence[Mapping[str, Any]] | Mapping[str, Sequence[Mapping[str, Any]]] | None = None,
    length: int | None = None,
    molecule_type: str | None = None,
) -> Path:
    """Convert DNA or protein sequence files (single or multi-record) based on extensions and content.

    Supported input extensions: ``.gb``, ``.gbk``, ``.genbank``, ``.gp``, ``.gpff``,
    ``.fa``, ``.fasta``, ``.fna``, ``.fas``, ``.faa``, ``.pep``, ``.prot``, ``.dna`` (SnapGene),
    ``.txt``, or a raw sequence string.
    Supported output extensions: ``.gb``, ``.gbk``, ``.genbank``, ``.gp``, ``.gpff``,
    ``.fa``, ``.fasta``, ``.fna``, ``.faa``, ``.pep``, ``.prot``, ``.txt``.
    """
    out_fmt, out_ext = _detect_output_format(out_path)
    parsed = read_sequence_records(
        in_path,
        name=name,
        length=length,
        molecule_type=molecule_type,
    )

    mol_types = {rec.molecule_type for rec in parsed}
    if out_ext in PROTEIN_ONLY_EXTENSIONS and "dna" in mol_types:
        raise UnsupportedFormatError(
            f"Output extension {out_ext!r} is for protein sequences, but input was detected as DNA. "
            "Pass --molecule-type protein if the input is an ambiguous protein sequence, "
            "or choose a DNA output extension (.gb, .gbk, .genbank, .fa, .fasta, .fna, .txt)."
        )
    if out_ext in DNA_ONLY_EXTENSIONS and "protein" in mol_types:
        raise UnsupportedFormatError(
            f"Output extension {out_ext!r} is for DNA sequences, but input was detected as protein. "
            "Choose a protein-compatible output extension (.faa, .pep, .prot, .fa, .fasta, .gb, .gbk, .genbank, .gp, .txt)."
        )

    dest = Path(out_path)
    dest.parent.mkdir(parents=True, exist_ok=True)
    flat_feats, by_rec = _load_features_data(features)
    multi = len(parsed) > 1

    if out_fmt == "genbank":
        out_records = [
            _build_genbank_record(
                rec,
                circular=circular,
                extra_features=_match_record_features(rec.name, flat_feats, by_rec, multi_record=multi),
            )
            for rec in parsed
        ]
        SeqIO.write(out_records, str(dest), "genbank")
    elif out_fmt == "fasta":
        out_records = [
            SeqRecord(
                rec.seq.upper(),
                id=re.sub(r"\s+", "_", rec.name) or "sequence",
                description=rec.description,
            )
            for rec in parsed
        ]
        SeqIO.write(out_records, str(dest), "fasta")
    elif out_fmt == "txt":
        if len(parsed) > 1:
            raise ValueError(
                f"Cannot write {len(parsed)} records to plain text (.txt) without losing record boundaries; "
                "use FASTA (.fasta/.faa) or GenBank (.gb) instead."
            )
        dest.write_text(f"{str(parsed[0].seq).upper()}\n", encoding="utf-8")
    elif out_fmt == "snapgene":
        out_records = [
            _build_genbank_record(
                rec,
                circular=circular,
                extra_features=_match_record_features(rec.name, flat_feats, by_rec, multi_record=multi),
            )
            for rec in parsed
        ]
        SeqIO.write(out_records, str(dest), "snapgene")
    else:  # pragma: no cover - defensive
        raise UnsupportedFormatError(f"Unsupported output format: {out_fmt!r}")

    return dest
