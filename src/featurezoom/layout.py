from __future__ import annotations

import re
from typing import Sequence

from .models import (
    Config,
    Feature,
    PanelLayout,
    PlacedFeature,
    PlacedLabel,
    Rect,
    ZoomLevel,
)
from .palette import darken_color, label_text_color, resolve_feature_color

_CHAR_WIDTH_FACTOR = 0.62  # conservative average glyph width in ems for sans-serif
_LINE_HEIGHT_FACTOR = 1.28
_PT_PER_INCH = 72.0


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
    drop_labels = (*config.drop_labels, *level.drop_labels)

    visible: list[Feature] = []
    for feat in features:
        if feat.end < level.start or feat.start > level.end:
            continue
        if config.drop_source and feat.feature_type.lower() == "source":
            continue
        if only_labels is not None and not _matches_filter_set(feat.label, only_labels):
            continue
        if drop_labels and _matches_filter_set(feat.label, drop_labels):
            continue
        visible.append(feat)
    return visible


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

    feature_band_h = num_lanes * lane_pitch
    bottom_margin = 0.42  # coordinate axis ticks + breathing room
    top_margin = 0.34     # panel header / zoom label

    below_start_y = bottom_margin
    baseline_y = below_start_y + below_total_h + (track_to_label_gap if below_row_count else 0.08)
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
    cursor = baseline_y - (track_to_label_gap if below_row_count else 0.08)
    for h in below_row_heights:
        below_y1.append(cursor)
        cursor -= h + label_gap_y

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
            next_zoom_label = next_zoom.label or f"{nz_start}-{nz_end} bp"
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
