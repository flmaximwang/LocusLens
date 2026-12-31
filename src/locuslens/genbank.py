from __future__ import annotations

from pathlib import Path
from typing import Sequence

from Bio.SeqFeature import CompoundLocation, SeqFeature

from .convert import ParsedSequenceRecord, read_sequence_records
from .models import Feature, FeatureCollection

_LABEL_QUALIFIERS = (
    "label",
    "name",
    "region_name",
    "site_type",
    "bond_type",
    "gene",
    "product",
    "locus_tag",
    "note",
)


class MultiRecordError(ValueError):
    """Raised when a multi-record sequence file requires explicit record selection or all-records mode."""

    def __init__(self, message: str, records: Sequence[FeatureCollection]) -> None:
        super().__init__(message)
        self.records = list(records)


def _extract_label(seq_feature: SeqFeature) -> str:
    qualifiers = seq_feature.qualifiers
    for key in _LABEL_QUALIFIERS:
        values = qualifiers.get(key)
        if values:
            text = str(values[0]).strip()
            if text:
                return text
    return seq_feature.type


def _clean_qualifiers(seq_feature: SeqFeature) -> dict[str, list[str]]:
    return {
        str(key): [str(value) for value in values]
        for key, values in seq_feature.qualifiers.items()
    }


def _split_wraparound(
    seq_feature: SeqFeature,
    seq_length: int,
    label: str,
    qualifiers: dict[str, list[str]],
) -> list[Feature]:
    """Convert a BioPython SeqFeature (including origin-spanning locations) to 1-based Features."""
    location = seq_feature.location
    if location is None:
        return []
    strand = int(location.strand) if location.strand is not None else 0

    if isinstance(location, CompoundLocation) and len(location.parts) > 1:
        start_0 = int(location.start)
        end_0 = int(location.end)
        part_starts = [int(p.start) for p in location.parts]
        part_ends = [int(p.end) for p in location.parts]
        spans_origin = (0 in part_starts) and (seq_length in part_ends)
        if spans_origin:
            result: list[Feature] = []
            for part in location.parts:
                p_start = int(part.start) + 1
                p_end = int(part.end)
                if p_start <= p_end:
                    result.append(
                        Feature(
                            start=p_start,
                            end=p_end,
                            feature_type=seq_feature.type,
                            label=label,
                            strand=strand,
                            qualifiers=qualifiers,
                            is_wrapped=True,
                        )
                    )
            return result
        return [
            Feature(
                start=start_0 + 1,
                end=end_0,
                feature_type=seq_feature.type,
                label=label,
                strand=strand,
                qualifiers=qualifiers,
            )
        ]

    start = int(location.start) + 1
    end = int(location.end)
    if start > end:
        return []
    return [
        Feature(
            start=start,
            end=end,
            feature_type=seq_feature.type,
            label=label,
            strand=strand,
            qualifiers=qualifiers,
        )
    ]


def _parsed_to_feature_collection(parsed: ParsedSequenceRecord) -> FeatureCollection:
    sequence = str(parsed.seq).upper()
    seq_length = len(sequence)
    features: list[Feature] = []
    for seq_feature in parsed.features:
        label = _extract_label(seq_feature)
        qualifiers = _clean_qualifiers(seq_feature)
        features.extend(_split_wraparound(seq_feature, seq_length, label, qualifiers))
    return FeatureCollection(
        features,
        length=seq_length,
        name=parsed.name,
        description=parsed.description,
        topology=parsed.topology,
        sequence=sequence,
        molecule_type=parsed.molecule_type,
    )


def format_record_list(records: Sequence[FeatureCollection]) -> str:
    return "\n".join(
        f"  {idx}: {rec.name} ({rec.length:,} {rec.unit_label})"
        for idx, rec in enumerate(records, start=1)
    )


def select_record(records: Sequence[FeatureCollection], selector: str | int) -> FeatureCollection:
    """Select one record by exact/case-insensitive name or 1-based index."""
    if not records:
        raise ValueError("No records available to select from.")

    if isinstance(selector, int) and not isinstance(selector, bool):
        if 1 <= selector <= len(records):
            return records[selector - 1]
        raise ValueError(
            f"Record index {selector} out of range (1..{len(records)}).\n"
            f"Available records:\n{format_record_list(records)}"
        )

    sel_str = str(selector).strip()
    for rec in records:
        if rec.name == sel_str:
            return rec
    sel_lower = sel_str.lower()
    for rec in records:
        if rec.name.lower() == sel_lower:
            return rec

    if sel_str.isdigit():
        idx = int(sel_str)
        if 1 <= idx <= len(records):
            return records[idx - 1]
        raise ValueError(
            f"Record index {idx} out of range (1..{len(records)}).\n"
            f"Available records:\n{format_record_list(records)}"
        )

    raise ValueError(
        f"Record {sel_str!r} not found.\nAvailable records:\n{format_record_list(records)}"
    )


def load_records(
    path: str | Path,
    *,
    molecule_type: str | None = None,
) -> list[FeatureCollection]:
    """Load all sequence records from a GenBank/GenPept, FASTA, SnapGene, or plain-text file."""
    file_path = Path(path)
    parsed = read_sequence_records(file_path, molecule_type=molecule_type)
    return [_parsed_to_feature_collection(rec) for rec in parsed]


def features_from_file(
    path: str | Path,
    *,
    record: str | int | None = None,
    molecule_type: str | None = None,
) -> FeatureCollection:
    """Load a single sequence record (DNA or protein) from a GenBank, FASTA, SnapGene, or text file.

    Raises :class:`MultiRecordError` if the file contains multiple records and ``record`` is ``None``.
    """
    file_path = Path(path)
    records = load_records(file_path, molecule_type=molecule_type)
    if record is not None:
        return select_record(records, record)
    if len(records) > 1:
        raise MultiRecordError(
            f"Input '{file_path}' contains {len(records)} records; cannot silently select one.\n"
            f"Available records:\n{format_record_list(records)}\n"
            "Select one with --record <name|index> or render all with --all --out-dir <dir>.",
            records=records,
        )
    return records[0]


def features_from_genbank(
    path: str | Path,
    *,
    record: str | int | None = None,
    molecule_type: str | None = None,
) -> FeatureCollection:
    """Read a GenBank/GenPept file and return a :class:`FeatureCollection`.

    Coordinates are normalized to 1-based inclusive positions. Origin-spanning
    features on circular plasmids are split into wrapped segments so linear
    rendering preserves them cleanly. Supports both DNA and protein GenBank records.
    """
    return features_from_file(path, record=record, molecule_type=molecule_type)
