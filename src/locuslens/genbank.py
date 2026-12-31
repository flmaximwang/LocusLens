from __future__ import annotations

from pathlib import Path

from Bio import SeqIO
from Bio.SeqFeature import CompoundLocation, SeqFeature

from .models import Feature, FeatureCollection

_LABEL_QUALIFIERS = ("label", "gene", "product", "locus_tag", "note")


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


def features_from_genbank(path: str | Path) -> FeatureCollection:
    """Read a GenBank file and return a :class:`FeatureCollection`.

    Coordinates are normalized to 1-based inclusive positions. Origin-spanning
    features on circular plasmids are split into wrapped segments so linear
    rendering preserves them cleanly.
    """
    gb_path = Path(path)
    record = SeqIO.read(str(gb_path), "genbank")
    seq_length = len(record.seq)
    sequence = str(record.seq).upper()
    topology = str(record.annotations.get("topology", "linear"))

    features: list[Feature] = []
    for seq_feature in record.features:
        label = _extract_label(seq_feature)
        qualifiers = _clean_qualifiers(seq_feature)
        features.extend(_split_wraparound(seq_feature, seq_length, label, qualifiers))

    return FeatureCollection(
        features,
        length=seq_length,
        name=record.name or record.id or gb_path.stem,
        description=record.description or "",
        topology=topology,
        sequence=sequence,
    )
