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
    candidate = Path(seq_or_path)
    is_path = isinstance(seq_or_path, Path) or candidate.exists()

    if is_path:
        suffix = candidate.suffix.lower()
        if suffix in {".gb", ".gbk", ".genbank"}:
            record = SeqIO.read(str(candidate), "genbank")
            seq = record.seq
            rec_name = name or record.name or record.id or candidate.stem
            existing_features = list(record.features)
            topology = str(record.annotations.get("topology", "circular"))
        elif suffix in {".fa", ".fasta", ".fna", ".fas"}:
            record = SeqIO.read(str(candidate), "fasta")
            seq = record.seq
            rec_name = name or record.id or candidate.stem
        elif suffix == ".dna":
            record = SeqIO.read(str(candidate), "snapgene")
            seq = record.seq
            rec_name = name or record.name or record.id or candidate.stem
            existing_features = list(record.features)
            topology = str(record.annotations.get("topology", "circular"))
        else:
            raw_text = candidate.read_text(encoding="utf-8")
            cleaned = "".join(
                line.strip() for line in raw_text.splitlines() if line.strip() and not line.startswith(">")
            )
            if not cleaned or not _DNA_RE.match(cleaned):
                raise ValueError(f"File {candidate} does not contain valid DNA sequence")
            seq = Seq(cleaned.upper())
            rec_name = name or candidate.stem
    else:
        raw = re.sub(r"\s+", "", str(seq_or_path)).upper()
        if not raw or not _DNA_RE.match(raw):
            raise ValueError("Input must be an existing sequence file or a valid raw DNA string")
        seq = Seq(raw)
        rec_name = name or "sequence"

    if length is not None:
        if length <= 0:
            raise ValueError(f"length must be positive, got {length}")
        if len(seq) < length:
            seq = seq + Seq("N" * (length - len(seq)))
        elif len(seq) > length:
            seq = seq[:length]

    return seq, rec_name, existing_features, topology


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
    seq_len = len(seq)
    # Locus names in GenBank are capped cleanly at 16 chars by BioPython; keep id/accession full.
    locus_name = re.sub(r"\s+", "_", rec_name)[:16] or "sequence"

    all_features = [feat for feat in existing_features if feat.type.lower() != "source"]
    all_features.append(
        SeqFeature(
            location=FeatureLocation(0, seq_len, strand=1),
            type="source",
            qualifiers={"mol_type": ["other DNA"]},
        )
    )
    for entry in _load_features_spec(features):
        all_features.append(_build_seq_feature(entry, seq_len))

    record = SeqRecord(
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
    out_path = Path(out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(record, str(out_path), "genbank")
    return out_path
