from __future__ import annotations

import re
from typing import Sequence

from Bio.Seq import Seq

from .models import (
    Config,
    Feature,
    FeatureCollection,
    PanelLayout,
    PlacedFeature,
    PlacedLabel,
    Rect,
    TranslationTrack,
    ZoomLevel,
)
from .palette import darken_color, label_text_color, resolve_feature_color

_CHAR_WIDTH_FACTOR = 0.62  # conservative average glyph width in ems for sans-serif
_MONO_FONT_SIZE_PT = 6.4
_MONO_CHAR_WIDTH_FACTOR = 0.62  # conservative monospace advance in ems
_SEQ_TEXT_X_IN = 0.08
_SEQ_TEXT_RIGHT_PAD_IN = 0.08
_COORD_FIELD_MIN_CHARS = 6
_LINE_HEIGHT_FACTOR = 1.28
_PT_PER_INCH = 72.0
_AUTO_SEQ_BP_PER_INCH = 60.0
_ALIGNED_MIN_BP_WIDTH_IN = 0.082  # ~5.9 pt per base for clean 1:1 aligned letters


def _mono_char_width_in() -> float:
    return _MONO_FONT_SIZE_PT * _MONO_CHAR_WIDTH_FACTOR / _PT_PER_INCH


def mono_line_width_in(text: str) -> float:
    """Conservative rendered width in inches of a single monospace line."""
    return len(text) * _mono_char_width_in()


def _mono_line_chars_fit(plot_width: float) -> int:
    """Maximum monospace characters that fit inside the panel text margins."""
    usable = plot_width - _SEQ_TEXT_X_IN - _SEQ_TEXT_RIGHT_PAD_IN
    if usable <= 0.0:
        return 0
    return max(1, int(usable / _mono_char_width_in()))


def _wrapped_coord_width(start_bp: int, end_bp: int) -> int:
    """Shared gutter width (chars) for wrapped bp coordinates and AA indices."""
    return max(
        _COORD_FIELD_MIN_CHARS,
        len(f"{start_bp:,}"),
        len(f"{end_bp:,}"),
    )


def _wrapped_chunk_chars(max_line_chars: int, coord_width: int) -> int:
    """Sequence columns per wrapped line, shared by DNA and AA rows."""
    return max_line_chars - 2 * coord_width - 4


def _norm_label(label: str) -> str:
    return re.sub(r"\s+", " ", label.strip().lower())


def _completeness_score(feat: Feature) -> tuple[int, int, int, int]:
    return (
        feat.length,
        len(feat.qualifiers),
        sum(len(vals) for vals in feat.qualifiers.values()),
        -feat.start,
    )


def dedupe_features(
    features: Sequence[Feature],
    mode: bool | str = True,
) -> tuple[list[Feature], int]:
    """Deduplicate features with identical labels.

    Modes:
    - ``False``: keep all features unchanged.
    - ``True`` or ``"overlap"``: merge features with the same normalized label
      whose coordinates overlap (including identical or nested spans), keeping
      the longest / most complete entry.
    - ``"label"``: keep only the single longest / most complete feature per
      normalized label regardless of coordinates.

    Returns ``(deduped_features, dropped_count)``.
    """
    if mode is False:
        return list(features), 0
    if mode is True:
        norm_mode = "overlap"
    elif isinstance(mode, str):
        norm_mode = mode.strip().lower()
        if norm_mode in ("false", "no", "0", "none", "off"):
            return list(features), 0
        if norm_mode in ("true", "yes", "1"):
            norm_mode = "overlap"
    else:
        raise ValueError(f"Unsupported dedupe mode: {mode!r}")
    if norm_mode not in ("overlap", "label"):
        raise ValueError(f"Unsupported dedupe mode: {mode!r}")

    # Group by normalized label while preserving stable order.
    by_label: dict[str, list[Feature]] = {}
    for feat in features:
        by_label.setdefault(_norm_label(feat.label), []).append(feat)

    kept: list[Feature] = []
    dropped = 0
    for group in by_label.values():
        if len(group) == 1:
            kept.append(group[0])
            continue
        if norm_mode == "label":
            best = max(group, key=_completeness_score)
            kept.append(best)
            dropped += len(group) - 1
        else:
            # Process most complete first so weaker overlapping duplicates are dropped.
            ordered = sorted(group, key=_completeness_score, reverse=True)
            accepted: list[Feature] = []
            for candidate in ordered:
                overlaps_existing = any(
                    not (candidate.end < ex.start or ex.end < candidate.start)
                    for ex in accepted
                )
                if overlaps_existing:
                    dropped += 1
                else:
                    accepted.append(candidate)
            kept.extend(accepted)

    kept.sort(key=lambda f: (f.start, f.end, f.label, f.feature_type))
    return kept, dropped


def _split_wrappable_tokens(text: str) -> list[str]:
    """Split text at spaces and underscores while keeping underscores attached."""
    parts = re.split(r"(\s+|_)", text.strip())
    tokens: list[str] = []
    current = ""
    for part in parts:
        if not part:
            continue
        if part.isspace():
            if current:
                tokens.append(current)
                current = ""
        elif part == "_":
            current += "_"
            tokens.append(current)
            current = ""
        else:
            current += part
    if current:
        tokens.append(current)
    return tokens if tokens else [text.strip()]


def wrap_label(text: str, max_chars: int = 20) -> tuple[str, ...]:
    """Wrap a label at spaces and underscores, never breaking mid-word.

    Tokens that individually exceed ``max_chars`` are placed on their own line intact.
    """
    cleaned = text.strip()
    if not cleaned:
        return ("",)
    if max_chars <= 0 or len(cleaned) <= max_chars:
        return (cleaned,)

    tokens = _split_wrappable_tokens(cleaned)
    lines: list[str] = []
    current = ""

    for token in tokens:
        if not current:
            current = token
            continue
        sep = "" if current.endswith("_") else " "
        candidate = f"{current}{sep}{token}"
        if len(candidate) <= max_chars:
            current = candidate
        else:
            lines.append(current)
            current = token
    if current:
        lines.append(current)
    return tuple(lines)


def estimate_text_size_in(lines: Sequence[str], font_size: float) -> tuple[float, float]:
    """Estimate (width, height) in inches for wrapped label lines."""
    max_len = max((len(line) for line in lines), default=1)
    width_pt = max_len * font_size * _CHAR_WIDTH_FACTOR
    height_pt = len(lines) * font_size * _LINE_HEIGHT_FACTOR
    pad_x = 0.08
    pad_y = 0.035
    return width_pt / _PT_PER_INCH + pad_x, height_pt / _PT_PER_INCH + pad_y


def _matches_filter_set(label: str, candidates: Sequence[str]) -> bool:
    label_lower = label.lower()
    return any(item.lower() == label_lower for item in candidates)


def filter_features_for_level(
    features: Sequence[Feature],
    config: Config,
    level: ZoomLevel,
) -> list[Feature]:
    """Return all features overlapping the zoom level and allowed by config/level filters."""
    only_labels = level.only_labels if level.only_labels is not None else config.only_labels
    hidden_labels = (
        *config.drop_labels,
        *config.hide_labels,
        *level.drop_labels,
        *level.hide_labels,
    )
    min_frac = (
        level.min_length_fraction
        if level.min_length_fraction is not None
        else config.min_length_fraction
    )
    max_frac = (
        level.max_length_fraction
        if level.max_length_fraction is not None
        else config.max_length_fraction
    )
    level_span = float(level.span)

    visible: list[Feature] = []
    for feat in features:
        if feat.end < level.start or feat.start > level.end:
            continue
        if config.drop_source and feat.feature_type.lower() == "source":
            continue
        if only_labels is not None and not _matches_filter_set(feat.label, only_labels):
            continue
        if hidden_labels and _matches_filter_set(feat.label, hidden_labels):
            continue
        if min_frac is not None or max_frac is not None:
            vis_span = float(min(feat.end, level.end) - max(feat.start, level.start) + 1)
            frac = vis_span / level_span
            if min_frac is not None and frac < min_frac:
                continue
            if max_frac is not None and frac > max_frac:
                continue
        visible.append(feat)
    return visible


def resolve_sequence_threshold_bp(plot_width: float, config: Config, level: ZoomLevel) -> int:
    """Return the bp threshold below which ``show_sequence='auto'`` displays sequence."""
    if level.sequence_threshold_bp is not None:
        return level.sequence_threshold_bp
    if config.sequence_threshold_bp is not None:
        return config.sequence_threshold_bp
    return max(1, int(round(plot_width * _AUTO_SEQ_BP_PER_INCH)))


def should_show_sequence(
    config: Config,
    level: ZoomLevel,
    plot_width: float,
    has_sequence: bool,
) -> bool:
    """Resolve whether nucleotide sequence should be displayed on a given level."""
    if not has_sequence:
        return False
    setting = level.show_sequence if level.show_sequence is not None else config.show_sequence
    if setting is True:
        return True
    if setting is False:
        return False
    threshold = resolve_sequence_threshold_bp(plot_width, config, level)
    return level.span <= threshold


def _translate_cds_for_level(
    feat: Feature,
    full_seq: str,
    level: ZoomLevel,
    mode: str,
    max_line_chars: int,
    coord_width: int | None = None,
) -> tuple[tuple[tuple[float, str], ...], tuple[str, ...]]:
    """Compute aligned codon residues or wrapped AA lines for a CDS overlapping ``level``."""
    if not full_seq:
        return (), ()
    f_start = max(1, feat.start)
    f_end = min(len(full_seq), feat.end)
    if f_start > f_end:
        return (), ()

    table_raw = feat.qualifiers.get("transl_table", ["11"])[0]
    try:
        table = int(table_raw)
    except ValueError:
        table = 11

    cds_dna = full_seq[f_start - 1 : f_end]
    qual_trans = feat.qualifiers.get("translation", [])
    if qual_trans and len(qual_trans[0]) > 0:
        aa_seq = qual_trans[0].strip()
    else:
        if feat.strand < 0:
            cds_dna_oriented = str(Seq(cds_dna).reverse_complement())
        else:
            cds_dna_oriented = cds_dna
        usable = (len(cds_dna_oriented) // 3) * 3
        aa_seq = str(Seq(cds_dna_oriented[:usable]).translate(table=table)) if usable >= 3 else ""

    if not aa_seq:
        return (), ()

    if mode == "aligned":
        residues: list[tuple[float, str]] = []
        if feat.strand >= 0:
            for idx, aa in enumerate(aa_seq):
                codon_start = f_start + idx * 3
                codon_end = codon_start + 2
                if codon_end < level.start or codon_start > level.end:
                    continue
                mid_bp = codon_start + 1.0
                if level.start <= mid_bp <= level.end:
                    residues.append((mid_bp, aa))
        else:
            for idx, aa in enumerate(aa_seq):
                codon_end = f_end - idx * 3
                codon_start = codon_end - 2
                if codon_end < level.start or codon_start > level.end:
                    continue
                mid_bp = codon_start + 1.0
                if level.start <= mid_bp <= level.end:
                    residues.append((mid_bp, aa))
        return tuple(residues), ()

    # Wrapped mode: slice residues overlapping [level.start, level.end].
    ov_residues: list[tuple[int, str]] = []
    for idx, aa in enumerate(aa_seq):
        if feat.strand >= 0:
            c_start = f_start + idx * 3
            c_end = c_start + 2
        else:
            c_end = f_end - idx * 3
            c_start = c_end - 2
        if c_end >= level.start and c_start <= level.end:
            ov_residues.append((idx + 1, aa))
    if not ov_residues:
        return (), ()
    first_aa = ov_residues[0][0]
    sub_aa = "".join(ch for _, ch in ov_residues)
    last_aa = first_aa + len(sub_aa) - 1
    gutter = coord_width if coord_width is not None else max(
        _COORD_FIELD_MIN_CHARS,
        len(str(first_aa)),
        len(str(last_aa)),
    )
    chunk = _wrapped_chunk_chars(max_line_chars, gutter)
    if chunk < 1:
        return (), ()
    lines: list[str] = [_wrapped_translation_header(feat.label, first_aa, last_aa, max_line_chars)]
    for offset in range(0, len(sub_aa), chunk):
        seg = sub_aa[offset : offset + chunk]
        a0 = first_aa + offset
        a1 = a0 + len(seg) - 1
        # Mirror the DNA coordinate layout: AA start index | sequence | AA end index.
        lines.append(f"{a0:>{gutter}}  {seg}  {a1:<{gutter}}")
    return (), tuple(lines)


def _wrapped_translation_header(
    label: str,
    first_aa: int,
    last_aa: int,
    max_line_chars: int,
) -> str:
    """Header line naming the CDS label and the AA span shown in the wrapped track."""
    if max_line_chars <= 0:
        return ""
    range_text = f"AA {first_aa}–{last_aa}"
    if len(range_text) >= max_line_chars:
        return range_text[:max_line_chars]
    label_budget = max_line_chars - len(range_text) - 1
    display_label = label.strip()
    if len(display_label) > label_budget:
        display_label = display_label[: label_budget - 1] + "…" if label_budget > 1 else ""
    if not display_label:
        return range_text
    return f"{display_label} {range_text}"


def _wrap_dna_lines(
    seq_slice: str,
    start_bp: int,
    max_line_chars: int,
    coord_width: int | None = None,
) -> tuple[str, ...]:
    if not seq_slice or max_line_chars <= 0:
        return ()
    end_bp = start_bp + len(seq_slice) - 1
    gutter = coord_width if coord_width is not None else _wrapped_coord_width(start_bp, end_bp)
    chunk = _wrapped_chunk_chars(max_line_chars, gutter)
    if chunk < 1:
        return ()
    lines: list[str] = []
    for offset in range(0, len(seq_slice), chunk):
        seg = seq_slice[offset : offset + chunk]
        p0 = start_bp + offset
        p1 = p0 + len(seg) - 1
        lines.append(f"{p0:>{gutter},}  {seg}  {p1:<{gutter},}")
    return tuple(lines)


def _feature_height_in(feature_type: str, base_height: float) -> float:
    ftype = feature_type.lower()
    if ftype == "cds":
        return base_height
    if ftype in ("promoter", "terminator", "rbs"):
        return base_height * 0.92
    if ftype in ("protein_bind", "misc_binding", "primer_bind"):
        return base_height * 0.78
    return base_height * 0.88


def _clamp_box_x(x0: float, x1: float, plot_width: float) -> tuple[float, float]:
    box_w = x1 - x0
    if box_w >= plot_width:
        return 0.0, plot_width
    if x0 < 0.0:
        return 0.0, box_w
    if x1 > plot_width:
        return plot_width - box_w, plot_width
    return x0, x1


def _find_free_lane(
    x0: float,
    x1: float,
    lane_intervals: list[list[tuple[float, float]]],
    gap: float,
) -> int:
    for lane_idx, intervals in enumerate(lane_intervals):
        if all(x1 + gap <= a or x0 - gap >= b for a, b in intervals):
            intervals.append((x0, x1))
            return lane_idx
    lane_intervals.append([(x0, x1)])
    return len(lane_intervals) - 1


def _find_free_row(
    preferred_cx: float,
    box_w: float,
    plot_width: float,
    row_intervals: list[list[tuple[float, float]]],
    gap: float,
) -> tuple[int, float, float]:
    raw_x0 = preferred_cx - 0.5 * box_w
    raw_x1 = preferred_cx + 0.5 * box_w
    x0, x1 = _clamp_box_x(raw_x0, raw_x1, plot_width)

    for row_idx, intervals in enumerate(row_intervals):
        if all(x1 + gap <= a or x0 - gap >= b for a, b in intervals):
            return row_idx, x0, x1
    return len(row_intervals), x0, x1


def _record_row(
    row_intervals: list[list[tuple[float, float]]],
    row_idx: int,
    x0: float,
    x1: float,
) -> None:
    while len(row_intervals) <= row_idx:
        row_intervals.append([])
    row_intervals[row_idx].append((x0, x1))


def layout_panel(
    features: Sequence[Feature],
    config: Config,
    level: ZoomLevel,
    index: int,
    plot_width: float,
    next_zoom: ZoomLevel | None = None,
) -> PanelLayout:
    """Compute collision-free feature lanes and label rows for a single zoom panel."""
    visible = filter_features_for_level(features, config, level)
    dedupe_mode = level.dedupe if level.dedupe is not None else config.dedupe
    visible, deduped_count = dedupe_features(visible, mode=dedupe_mode)
    span = max(1.0, float(level.end - level.start + 1))

    def bp_to_x(bp: float) -> float:
        return (bp - level.start) / span * plot_width

    def bp_end_to_x(bp: float) -> float:
        return (bp - level.start + 1.0) / span * plot_width

    base_feat_h = 0.24
    lane_pitch = 0.30
    min_feat_w = 0.065
    feat_gap = 0.025
    label_gap_x = 0.06
    label_gap_y = 0.055
    track_to_label_gap = 0.14

    # Sort wide features first so nested sub-features stack cleanly outward.
    sorted_visible = sorted(
        visible,
        key=lambda f: (
            -(min(f.end, level.end) - max(f.start, level.start)),
            f.start,
            f.feature_type,
            f.label,
        ),
    )

    lane_intervals: list[list[tuple[float, float]]] = []
    temp_placed: list[tuple[Feature, float, float, float, int, int, int, bool, bool, bool]] = []

    for feat in sorted_visible:
        vis_start = max(feat.start, level.start)
        vis_end = min(feat.end, level.end)
        clipped_left = feat.start < level.start
        clipped_right = feat.end > level.end

        x0 = bp_to_x(vis_start)
        x1 = bp_end_to_x(vis_end)
        true_cx = 0.5 * (x0 + x1)
        is_short = (x1 - x0) < min_feat_w
        if is_short:
            half = 0.5 * min_feat_w
            x0, x1 = _clamp_box_x(true_cx - half, true_cx + half, plot_width)

        lane = _find_free_lane(x0, x1, lane_intervals, feat_gap)
        temp_placed.append(
            (feat, x0, x1, true_cx, lane, vis_start, vis_end, is_short, clipped_left, clipped_right)
        )

    num_lanes = max(1, len(lane_intervals))

    # Build label specs in left-to-right order so row stacking flows naturally.
    max_chars = level.max_label_chars if level.max_label_chars is not None else config.max_label_chars

    ordered_for_labels = sorted(
        temp_placed,
        key=lambda item: (item[3], -(item[6] - item[5]), item[4], item[0].label),
    )

    above_intervals: list[list[tuple[float, float]]] = []
    below_intervals: list[list[tuple[float, float]]] = []
    label_specs: list[
        tuple[
            tuple[Feature, float, float, float, int, int, int, bool, bool, bool],
            str,
            tuple[str, ...],
            str,
            int,
            float,
            float,
            float,
        ]
    ] = []

    for idx_lbl, item in enumerate(ordered_for_labels):
        feat, x0, x1, true_cx, lane, vis_start, vis_end, is_short, cl, cr = item
        display_text = (
            f"{feat.label} ({feat.start}-{feat.end})"
            if config.show_coords_in_labels
            else feat.label
        )
        lines = wrap_label(display_text, max_chars=max_chars)
        box_w, box_h = estimate_text_size_in(lines, config.font_size)

        if feat.strand < 0:
            preferred_side = "below"
        elif feat.strand > 0:
            preferred_side = "above"
        else:
            preferred_side = "above" if (idx_lbl % 2 == 0) else "below"

        a_row, a_x0, a_x1 = _find_free_row(true_cx, box_w, plot_width, above_intervals, label_gap_x)
        b_row, b_x0, b_x1 = _find_free_row(true_cx, box_w, plot_width, below_intervals, label_gap_x)

        if preferred_side == "above":
            if a_row <= b_row + 1:
                side, row, lx0, lx1 = "above", a_row, a_x0, a_x1
            else:
                side, row, lx0, lx1 = "below", b_row, b_x0, b_x1
        else:
            if b_row <= a_row + 1:
                side, row, lx0, lx1 = "below", b_row, b_x0, b_x1
            else:
                side, row, lx0, lx1 = "above", a_row, a_x0, a_x1

        if side == "above":
            _record_row(above_intervals, row, lx0, lx1)
        else:
            _record_row(below_intervals, row, lx0, lx1)

        label_specs.append((item, display_text, lines, side, row, lx0, lx1, box_h))

    # Compute row heights (per row so multi-line labels get exact room).
    above_row_count = len(above_intervals)
    below_row_count = len(below_intervals)

    above_row_heights = [0.0] * above_row_count
    below_row_heights = [0.0] * below_row_count
    for _, _, _, side, row, _, _, box_h in label_specs:
        if side == "above":
            above_row_heights[row] = max(above_row_heights[row], box_h)
        else:
            below_row_heights[row] = max(below_row_heights[row], box_h)

    above_total_h = sum(above_row_heights) + max(0, above_row_count - 1) * label_gap_y
    below_total_h = sum(below_row_heights) + max(0, below_row_count - 1) * label_gap_y

    # Sequence & optional CDS translation band below baseline_y, above below-label rows.
    molecule_type = (
        config.molecule_type
        if config.molecule_type is not None
        else (features.molecule_type if isinstance(features, FeatureCollection) else "dna")
    )
    is_protein = molecule_type == "protein"
    unit_label = "aa" if is_protein else "bp"

    full_seq = features.sequence if isinstance(features, FeatureCollection) else ""
    seq_shown = should_show_sequence(config, level, plot_width, bool(full_seq))
    raw_trans_pref = level.show_translation if level.show_translation is not None else config.show_translation
    # In protein mode the sequence track is already amino acids; never translate CDS as DNA codons
    # or duplicate amino-acid translation rows from protein GenBank CDS/translation qualifiers.
    show_trans = False if is_protein else (bool(raw_trans_pref) if raw_trans_pref is not None else seq_shown)

    seq_mode = "none"
    seq_slice = ""
    seq_lines: tuple[str, ...] = ()
    raw_trans_tracks: list[TranslationTrack] = []
    seq_band_h = 0.0
    seq_top_pad = 0.06
    seq_bot_pad = 0.06
    nt_row_h = 0.16
    aa_row_h = 0.16
    wrap_line_h = 0.145

    if seq_shown:
        seq_start_idx = max(0, level.start - 1)
        seq_end_idx = min(len(full_seq), level.end)
        seq_slice = full_seq[seq_start_idx:seq_end_idx]
        bp_width_in = plot_width / span
        seq_mode = "aligned" if bp_width_in >= _ALIGNED_MIN_BP_WIDTH_IN else "wrapped"
        mono_chars_fit = _mono_line_chars_fit(plot_width)
        dna_end_bp = level.start + max(0, len(seq_slice) - 1)
        coord_width = _wrapped_coord_width(level.start, dna_end_bp)

        if seq_mode == "wrapped":
            seq_lines = _wrap_dna_lines(
                seq_slice,
                level.start,
                mono_chars_fit,
                coord_width=coord_width,
            )
            seq_band_h += seq_top_pad + len(seq_lines) * wrap_line_h
        else:
            seq_band_h += seq_top_pad + nt_row_h

        if show_trans:
            cds_feats = [
                f for f in visible if f.feature_type.lower() == "cds"
            ]
            cds_feats.sort(key=lambda f: (f.start, f.label))
            for cds in cds_feats:
                aligned_res, wrapped_lines = _translate_cds_for_level(
                    cds,
                    full_seq,
                    level,
                    seq_mode,
                    mono_chars_fit,
                    coord_width=coord_width,
                )
                if aligned_res or wrapped_lines:
                    cds_color = resolve_feature_color(
                        cds.feature_type,
                        cds.label,
                        type_overrides=config.colors,
                        label_overrides=config.label_colors,
                    )
                    raw_trans_tracks.append(
                        TranslationTrack(
                            feature=cds,
                            color=cds_color,
                            mode=seq_mode,
                            aligned_residues=aligned_res,
                            wrapped_lines=wrapped_lines,
                        )
                    )
                    if seq_mode == "aligned":
                        seq_band_h += aa_row_h
                    else:
                        seq_band_h += 0.04 + len(wrapped_lines) * wrap_line_h
        seq_band_h += seq_bot_pad

    feature_band_h = num_lanes * lane_pitch
    bottom_margin = 0.42  # coordinate axis ticks + breathing room
    top_margin = 0.34     # panel header / zoom label

    below_start_y = bottom_margin
    below_gap = track_to_label_gap if below_row_count else 0.08
    seq_band_y0 = below_start_y + below_total_h + (below_gap if below_row_count else 0.04)
    seq_band_y1 = seq_band_y0 + seq_band_h
    if seq_shown:
        baseline_y = seq_band_y1 + 0.04
    else:
        baseline_y = below_start_y + below_total_h + below_gap
    feature_top_y = baseline_y + 0.05 + feature_band_h
    above_start_y = feature_top_y + (track_to_label_gap if above_row_count else 0.08)
    panel_height = above_start_y + above_total_h + top_margin

    # Precompute y offsets for each row.
    above_y0: list[float] = []
    cursor = above_start_y
    for h in above_row_heights:
        above_y0.append(cursor)
        cursor += h + label_gap_y

    below_y1: list[float] = []
    cursor = (seq_band_y0 - 0.08) if seq_shown else (baseline_y - below_gap)
    for h in below_row_heights:
        below_y1.append(cursor)
        cursor -= h + label_gap_y

    # Compute final y positions for the sequence band and translation tracks.
    sequence_band_rect: Rect | None = None
    sequence_nt_y = 0.0
    placed_trans_tracks: list[TranslationTrack] = []
    if seq_shown:
        sequence_band_rect = Rect(x0=0.0, y0=seq_band_y0, x1=plot_width, y1=seq_band_y1)
        y_cur = seq_band_y1 - seq_top_pad
        if seq_mode == "aligned":
            sequence_nt_y = y_cur - 0.5 * nt_row_h
            y_cur -= nt_row_h
            for tr in raw_trans_tracks:
                ty1 = y_cur
                ty0 = y_cur - aa_row_h
                placed_trans_tracks.append(
                    TranslationTrack(
                        feature=tr.feature,
                        color=tr.color,
                        mode=tr.mode,
                        aligned_residues=tr.aligned_residues,
                        wrapped_lines=tr.wrapped_lines,
                        y_center=0.5 * (ty0 + ty1),
                        rect=Rect(x0=0.0, y0=ty0, x1=plot_width, y1=ty1),
                    )
                )
                y_cur = ty0
        else:
            block_h = len(seq_lines) * wrap_line_h
            sequence_nt_y = y_cur
            y_cur -= block_h
            for tr in raw_trans_tracks:
                y_cur -= 0.04
                th = len(tr.wrapped_lines) * wrap_line_h
                ty1 = y_cur
                ty0 = y_cur - th
                placed_trans_tracks.append(
                    TranslationTrack(
                        feature=tr.feature,
                        color=tr.color,
                        mode=tr.mode,
                        aligned_residues=tr.aligned_residues,
                        wrapped_lines=tr.wrapped_lines,
                        y_center=ty1,
                        rect=Rect(x0=0.0, y0=ty0, x1=plot_width, y1=ty1),
                    )
                )
                y_cur = ty0

    # Materialize PlacedFeature objects.
    placed_features: list[PlacedFeature] = []
    feature_lookup: dict[int, PlacedFeature] = {}
    for item in temp_placed:
        feat, x0, x1, true_cx, lane, vis_start, vis_end, is_short, cl, cr = item
        color = resolve_feature_color(
            feat.feature_type,
            feat.label,
            type_overrides=config.colors,
            label_overrides=config.label_colors,
        )
        border = darken_color(color)
        fh = _feature_height_in(feat.feature_type, base_feat_h)
        lane_center_y = baseline_y + 0.05 + lane * lane_pitch + 0.5 * lane_pitch
        fy0 = lane_center_y - 0.5 * fh
        fy1 = lane_center_y + 0.5 * fh
        pf = PlacedFeature(
            feature=feat,
            color=color,
            border_color=border,
            rect=Rect(x0=x0, y0=fy0, x1=x1, y1=fy1),
            lane=lane,
            visible_start=vis_start,
            visible_end=vis_end,
            anchor_x=true_cx,
            is_short=is_short,
            clipped_left=cl,
            clipped_right=cr,
        )
        placed_features.append(pf)
        feature_lookup[id(item)] = pf

    # Materialize PlacedLabel objects.
    placed_labels: list[PlacedLabel] = []
    for item, display_text, lines, side, row, lx0, lx1, box_h in label_specs:
        pf = feature_lookup[id(item)]
        if side == "above":
            y0 = above_y0[row]
            y1 = y0 + box_h
            anchor_y = pf.rect.y1
        else:
            y1 = below_y1[row]
            y0 = y1 - box_h
            anchor_y = pf.rect.y0
        placed_labels.append(
            PlacedLabel(
                placed_feature=pf,
                text=display_text,
                lines=lines,
                rect=Rect(x0=lx0, y0=y0, x1=lx1, y1=y1),
                side=side,
                row=row,
                anchor_x=pf.anchor_x,
                anchor_y=anchor_y,
                text_color=label_text_color(pf.color),
            )
        )

    # Highlight box for next zoom level (if nested inside this panel).
    next_zoom_range: tuple[int, int] | None = None
    next_zoom_label = ""
    next_zoom_rect: Rect | None = None
    if next_zoom is not None:
        nz_start = max(next_zoom.start, level.start)
        nz_end = min(next_zoom.end, level.end)
        if nz_start <= nz_end:
            next_zoom_range = (nz_start, nz_end)
            next_zoom_label = next_zoom.label or f"{nz_start}-{nz_end} {unit_label}"
            zx0 = bp_to_x(nz_start)
            zx1 = bp_end_to_x(nz_end)
            if zx1 - zx0 < 0.04:
                mid = 0.5 * (zx0 + zx1)
                zx0, zx1 = _clamp_box_x(mid - 0.02, mid + 0.02, plot_width)
            next_zoom_rect = Rect(
                x0=zx0,
                y0=baseline_y - 0.04,
                x1=zx1,
                y1=feature_top_y + 0.03,
            )

    layout = PanelLayout(
        level=level,
        index=index,
        plot_width=plot_width,
        panel_height=panel_height,
        baseline_y=baseline_y,
        features=placed_features,
        labels=placed_labels,
        feature_lanes=num_lanes,
        above_rows=above_row_count,
        below_rows=below_row_count,
        x_start=level.start,
        x_end=level.end,
        next_zoom=next_zoom_range,
        next_zoom_label=next_zoom_label,
        next_zoom_rect=next_zoom_rect,
        sequence_shown=seq_shown,
        sequence_mode=seq_mode,
        sequence_slice=seq_slice,
        sequence_lines=seq_lines,
        sequence_band_rect=sequence_band_rect,
        sequence_nt_y=sequence_nt_y,
        translation_tracks=placed_trans_tracks,
        deduped_count=deduped_count,
        molecule_type=molecule_type,
    )
    assert_no_overlaps(layout)
    return layout


def assert_no_overlaps(layout: PanelLayout, eps: float = 1e-4) -> None:
    """Assert all geometric non-overlap invariants for a computed panel layout."""
    # 1. No two feature boxes overlap in the same lane.
    by_lane: dict[int, list[PlacedFeature]] = {}
    for pf in layout.features:
        by_lane.setdefault(pf.lane, []).append(pf)
    for lane, items in by_lane.items():
        for i in range(len(items)):
            for j in range(i + 1, len(items)):
                if items[i].rect.overlaps(items[j].rect, eps=eps):
                    raise AssertionError(
                        f"Panel {layout.index} lane {lane}: feature overlap between "
                        f"{items[i].feature.label!r} ({items[i].rect}) and "
                        f"{items[j].feature.label!r} ({items[j].rect})"
                    )

    # 2. No two label boxes overlap.
    labels = layout.labels
    for i in range(len(labels)):
        for j in range(i + 1, len(labels)):
            if labels[i].rect.overlaps(labels[j].rect, eps=eps):
                raise AssertionError(
                    f"Panel {layout.index}: label overlap between "
                    f"{labels[i].text!r} ({labels[i].rect}) and "
                    f"{labels[j].text!r} ({labels[j].rect})"
                )

    # 3. No label box overlaps any feature box.
    for lbl in labels:
        for pf in layout.features:
            if lbl.rect.overlaps(pf.rect, eps=eps):
                raise AssertionError(
                    f"Panel {layout.index}: label {lbl.text!r} ({lbl.rect}) overlaps "
                    f"feature {pf.feature.label!r} ({pf.rect})"
                )

    # 4. If a sequence/translation band is present, no label or feature overlaps it.
    if layout.sequence_band_rect is not None:
        sb = layout.sequence_band_rect
        for lbl in labels:
            if lbl.rect.overlaps(sb, eps=eps):
                raise AssertionError(
                    f"Panel {layout.index}: label {lbl.text!r} ({lbl.rect}) overlaps "
                    f"sequence band ({sb})"
                )
        for pf in layout.features:
            if pf.rect.overlaps(sb, eps=eps):
                raise AssertionError(
                    f"Panel {layout.index}: feature {pf.feature.label!r} ({pf.rect}) overlaps "
                    f"sequence band ({sb})"
                )

    # 5. Wrapped monospace sequence/translation lines must stay inside the panel width.
    max_right = layout.plot_width - _SEQ_TEXT_RIGHT_PAD_IN
    for line in layout.sequence_lines:
        if _SEQ_TEXT_X_IN + mono_line_width_in(line) > max_right + eps:
            raise AssertionError(
                f"Panel {layout.index}: wrapped sequence line {line!r} overflows panel width "
                f"({_SEQ_TEXT_X_IN + mono_line_width_in(line):.3f} > {max_right:.3f})"
            )
    for tr in layout.translation_tracks:
        for line in tr.wrapped_lines:
            if _SEQ_TEXT_X_IN + mono_line_width_in(line) > max_right + eps:
                raise AssertionError(
                    f"Panel {layout.index}: wrapped translation line for "
                    f"{tr.feature.label!r} overflows panel width "
                    f"({_SEQ_TEXT_X_IN + mono_line_width_in(line):.3f} > {max_right:.3f})"
                )
