from __future__ import annotations

from dataclasses import replace
import re
from pathlib import Path
from typing import Sequence

import matplotlib

matplotlib.use("Agg", force=False)

import matplotlib.pyplot as plt
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle

from .config import config_from_dict, load_config, parse_feature_entries
from .convert import _load_features_data
from .genbank import features_from_file, load_records
from .layout import _MONO_FONT_SIZE_PT, _SEQ_TEXT_X_IN, layout_panel
from .models import (
    Config,
    Feature,
    FeatureCollection,
    PanelLayout,
    PlacedFeature,
    PlacedLabel,
    ZoomLevel,
)
from .palette import darken_color, lighten_color, resolve_feature_color

_ZOOM_HIGHLIGHT_COLOR = "#f59e0b"
_ZOOM_CONNECTOR_COLOR = "#94a3b8"
_AXIS_COLOR = "#334155"
_BACKBONE_COLOR = "#475569"
_BASE_COLORS = {
    "A": "#15803d",
    "T": "#b91c1c",
    "G": "#b45309",
    "C": "#1d4ed8",
}
_AA_COLORS = {
    # Hydrophobic aliphatic
    "A": "#b45309",
    "V": "#b45309",
    "I": "#b45309",
    "L": "#b45309",
    "M": "#b45309",
    # Aromatic
    "F": "#7c3aed",
    "W": "#7c3aed",
    "Y": "#7c3aed",
    # Positively charged
    "K": "#1d4ed8",
    "R": "#1d4ed8",
    "H": "#2563eb",
    # Negatively charged
    "D": "#b91c1c",
    "E": "#b91c1c",
    # Polar uncharged
    "S": "#15803d",
    "T": "#15803d",
    "N": "#15803d",
    "Q": "#15803d",
    # Special structural
    "C": "#0f766e",
    "G": "#475569",
    "P": "#c2410c",
    # Ambiguous / non-standard / stop
    "B": "#64748b",
    "Z": "#64748b",
    "X": "#64748b",
    "J": "#64748b",
    "U": "#0f766e",
    "O": "#1d4ed8",
    "*": "#dc2626",
}
_SVG_RC = {
    "svg.hashsalt": "locuslens",
    "svg.fonttype": "none",
    "font.family": "DejaVu Sans",
}
_MONO_FONT_FAMILY = ["DejaVu Sans Mono", "monospace"]


def _nice_tick_step(span: int, target_ticks: int = 8) -> int:
    if span <= 1:
        return 1
    raw = span / max(2, target_ticks)
    magnitude = 10 ** max(0, len(str(int(raw))) - 1)
    for factor in (1, 2, 2.5, 5, 10):
        step = factor * magnitude
        if step >= raw:
            return max(1, int(round(step)))
    return max(1, int(round(10 * magnitude)))


def _compute_ticks(start: int, end: int, target_ticks: int = 8) -> list[int]:
    span = end - start + 1
    step = _nice_tick_step(span, target_ticks=target_ticks)
    first = ((start + step - 1) // step) * step
    ticks: list[int] = []
    if start == 1 or (first - start) > step * 0.45:
        ticks.append(start)
    pos = first
    while pos <= end:
        if not ticks or (pos - ticks[-1]) >= step * 0.35:
            ticks.append(pos)
        pos += step
    if end - ticks[-1] > step * 0.45:
        ticks.append(end)
    return ticks


def _draw_arrow_poly(
    ax: plt.Axes,
    pf: PlacedFeature,
    *,
    hatch: str | None = None,
    lw: float = 0.85,
    head_ratio: float = 0.35,
    max_head: float = 0.14,
) -> None:
    x0, y0, x1, y1 = pf.rect.x0, pf.rect.y0, pf.rect.x1, pf.rect.y1
    w = x1 - x0
    h = y1 - y0
    ym = 0.5 * (y0 + y1)
    strand = pf.feature.strand
    head = min(max_head, w * head_ratio)

    if strand > 0 and not pf.clipped_right and w > 0.04:
        pts = [(x0, y0), (x1 - head, y0), (x1, ym), (x1 - head, y1), (x0, y1)]
    elif strand < 0 and not pf.clipped_left and w > 0.04:
        pts = [(x1, y0), (x0 + head, y0), (x0, ym), (x0 + head, y1), (x1, y1)]
    else:
        pts = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]

    patch = Polygon(
        pts,
        closed=True,
        facecolor=pf.color,
        edgecolor=pf.border_color,
        linewidth=lw,
        hatch=hatch,
        zorder=3,
    )
    ax.add_patch(patch)


def _draw_promoter(ax: plt.Axes, pf: PlacedFeature) -> None:
    x0, y0, x1, y1 = pf.rect.x0, pf.rect.y0, pf.rect.x1, pf.rect.y1
    w = x1 - x0
    h = y1 - y0
    ym = 0.5 * (y0 + y1)
    strand = pf.feature.strand
    # Base filled block on the track lane
    body = FancyBboxPatch(
        (x0, y0),
        w,
        h * 0.62,
        boxstyle="round,pad=0,rounding_size=0.015",
        facecolor=pf.color,
        edgecolor=pf.border_color,
        linewidth=0.8,
        zorder=3,
    )
    ax.add_patch(body)
    # Iconic bent promoter flag rising to y1
    flag_top = y1
    stem_x = x0 + 0.15 * w if strand >= 0 else x1 - 0.15 * w
    tip_x = x1 if strand >= 0 else x0
    if w < 0.08:
        tip_x = stem_x + (0.06 if strand >= 0 else -0.06)
    ax.plot(
        [stem_x, stem_x, tip_x],
        [y0 + h * 0.55, flag_top - 0.025, flag_top - 0.025],
        color=pf.border_color,
        linewidth=1.15,
        solid_capstyle="round",
        zorder=4,
    )
    head_dx = 0.028 if strand >= 0 else -0.028
    head_pts = [
        (tip_x - head_dx, flag_top + 0.005),
        (tip_x + head_dx * 0.35, flag_top - 0.025),
        (tip_x - head_dx, flag_top - 0.055),
    ]
    ax.add_patch(Polygon(head_pts, closed=True, facecolor=pf.border_color, edgecolor="none", zorder=4))


def _draw_terminator(ax: plt.Axes, pf: PlacedFeature) -> None:
    x0, y0, x1, y1 = pf.rect.x0, pf.rect.y0, pf.rect.x1, pf.rect.y1
    w = x1 - x0
    h = y1 - y0
    cx = 0.5 * (x0 + x1)
    body = FancyBboxPatch(
        (x0, y0),
        w,
        h * 0.52,
        boxstyle="round,pad=0,rounding_size=0.015",
        facecolor=pf.color,
        edgecolor=pf.border_color,
        linewidth=0.8,
        zorder=3,
    )
    ax.add_patch(body)
    # T-bar glyph sitting atop the terminator block
    cap_half = max(0.035, min(0.08, w * 0.45))
    cap_y = y1 - 0.015
    ax.plot([cx, cx], [y0 + h * 0.48, cap_y], color=pf.border_color, linewidth=1.35, zorder=4)
    ax.plot(
        [cx - cap_half, cx + cap_half],
        [cap_y, cap_y],
        color=pf.border_color,
        linewidth=2.0,
        solid_capstyle="round",
        zorder=4,
    )


def _draw_rep_origin(ax: plt.Axes, pf: PlacedFeature) -> None:
    x0, y0, x1, y1 = pf.rect.x0, pf.rect.y0, pf.rect.x1, pf.rect.y1
    w = x1 - x0
    h = y1 - y0
    rounding = min(0.09, 0.45 * h, 0.45 * w)
    patch = FancyBboxPatch(
        (x0, y0),
        w,
        h,
        boxstyle=f"round,pad=0,rounding_size={rounding}",
        facecolor=pf.color,
        edgecolor=pf.border_color,
        linewidth=0.95,
        linestyle="-",
        zorder=3,
    )
    ax.add_patch(patch)
    if w > 0.16:
        inner = FancyBboxPatch(
            (x0 + 0.03, y0 + 0.045),
            w - 0.06,
            h - 0.09,
            boxstyle=f"round,pad=0,rounding_size={min(0.05, 0.35 * (h - 0.09))}",
            facecolor="none",
            edgecolor=lighten_color(pf.color, 0.65),
            linewidth=0.8,
            zorder=3.2,
        )
        ax.add_patch(inner)


def _draw_protein_bind(ax: plt.Axes, pf: PlacedFeature) -> None:
    x0, y0, x1, y1 = pf.rect.x0, pf.rect.y0, pf.rect.x1, pf.rect.y1
    w = x1 - x0
    h = y1 - y0
    ym = 0.5 * (y0 + y1)
    point = min(0.045, w * 0.28)
    pts = [
        (x0, ym),
        (x0 + point, y0),
        (x1 - point, y0),
        (x1, ym),
        (x1 - point, y1),
        (x0 + point, y1),
    ]
    ax.add_patch(
        Polygon(pts, closed=True, facecolor=pf.color, edgecolor=pf.border_color, linewidth=0.85, zorder=3)
    )


def _draw_rbs(ax: plt.Axes, pf: PlacedFeature) -> None:
    x0, y0, x1, y1 = pf.rect.x0, pf.rect.y0, pf.rect.x1, pf.rect.y1
    w = x1 - x0
    h = y1 - y0
    cx = 0.5 * (x0 + x1)
    ax.add_patch(
        FancyBboxPatch(
            (x0, y0),
            w,
            h * 0.6,
            boxstyle="round,pad=0,rounding_size=0.02",
            facecolor=pf.color,
            edgecolor=pf.border_color,
            linewidth=0.8,
            zorder=3,
        )
    )
    ax.scatter([cx], [y1 - 0.03], s=26, facecolor=pf.color, edgecolor=pf.border_color, linewidth=0.8, zorder=4)


def _draw_feature(ax: plt.Axes, pf: PlacedFeature) -> None:
    ftype = pf.feature.feature_type.lower()
    if ftype == "cds":
        _draw_arrow_poly(ax, pf, lw=0.9)
    elif ftype in ("signal_peptide", "sig_peptide", "transit_peptide", "signal", "propeptide"):
        _draw_arrow_poly(ax, pf, hatch="///", lw=0.85)
    elif ftype == "promoter":
        _draw_promoter(ax, pf)
    elif ftype == "terminator":
        _draw_terminator(ax, pf)
    elif ftype == "rep_origin":
        _draw_rep_origin(ax, pf)
    elif ftype in ("protein_bind", "misc_binding", "primer_bind", "site", "active_site", "binding"):
        _draw_protein_bind(ax, pf)
    elif ftype == "rbs":
        _draw_rbs(ax, pf)
    elif pf.feature.strand != 0 and pf.rect.width >= 0.25 and ftype == "gene":
        _draw_arrow_poly(ax, pf, lw=0.8)
    else:
        rounding = min(0.03, 0.25 * pf.rect.height, 0.25 * pf.rect.width)
        ax.add_patch(
            FancyBboxPatch(
                (pf.rect.x0, pf.rect.y0),
                pf.rect.width,
                pf.rect.height,
                boxstyle=f"round,pad=0,rounding_size={rounding}",
                facecolor=pf.color,
                edgecolor=pf.border_color,
                linewidth=0.8,
                zorder=3,
            )
        )


def _draw_label(ax: plt.Axes, lbl: PlacedLabel, font_size: float) -> None:
    lx = lbl.rect.cx
    if lbl.side == "above":
        ly = lbl.rect.y0
        va = "bottom"
        line_y_end = lbl.rect.y0 + 0.008
    else:
        ly = lbl.rect.y1
        va = "top"
        line_y_end = lbl.rect.y1 - 0.008

    # Subtle leader line from feature anchor to label box edge.
    leader_color = darken_color(lbl.placed_feature.color, factor=0.82)
    line_x_end = max(lbl.rect.x0 + 0.04, min(lbl.rect.x1 - 0.04, lbl.anchor_x))
    ax.plot(
        [lbl.anchor_x, line_x_end],
        [lbl.anchor_y, line_y_end],
        color=leader_color,
        linewidth=0.65,
        alpha=0.72,
        zorder=2,
    )
    if lbl.placed_feature.is_short or abs(lbl.anchor_x - line_x_end) > 0.04:
        ax.scatter(
            [lbl.anchor_x],
            [lbl.anchor_y],
            s=5.5,
            color=leader_color,
            linewidths=0,
            zorder=4.5,
        )

    text = "\n".join(lbl.lines)
    ax.text(
        lx,
        lbl.rect.cy,
        text,
        ha="center",
        va="center",
        fontsize=font_size,
        fontweight="normal",
        color=lbl.text_color,
        linespacing=1.18,
        bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.7, "alpha": 0.9},
        zorder=5,
    )


def _draw_sequence_band(ax: plt.Axes, layout: PanelLayout, config: Config) -> None:
    if not layout.sequence_shown or layout.sequence_band_rect is None:
        return
    sb = layout.sequence_band_rect
    ax.add_patch(
        FancyBboxPatch(
            (sb.x0, sb.y0),
            sb.width,
            sb.height,
            boxstyle="round,pad=0,rounding_size=0.03",
            facecolor="#f8fafc",
            edgecolor="#cbd5e1",
            linewidth=0.7,
            zorder=1.2,
        )
    )
    if layout.sequence_mode == "aligned":
        span = max(1.0, float(layout.x_end - layout.x_start + 1))
        bp_w = layout.plot_width / span
        nt_fs = max(4.8, min(7.6, bp_w * 72.0 * 0.92))
        y_nt = layout.sequence_nt_y
        char_colors = _AA_COLORS if layout.is_protein else _BASE_COLORS
        for idx, base in enumerate(layout.sequence_slice):
            bp = layout.x_start + idx
            cx = (bp - layout.x_start + 0.5) / span * layout.plot_width
            ax.text(
                cx,
                y_nt,
                base,
                ha="center",
                va="center",
                fontsize=nt_fs,
                fontfamily=_MONO_FONT_FAMILY,
                fontweight="bold" if layout.is_protein else "normal",
                color=char_colors.get(base, "#475569"),
                zorder=3.5,
            )
        for tr in layout.translation_tracks:
            if tr.rect is None:
                continue
            aa_fs = max(5.2, min(7.6, bp_w * 72.0 * 1.15))
            tint_even = lighten_color(tr.color, 0.86)
            tint_odd = lighten_color(tr.color, 0.94)
            text_col = darken_color(tr.color, 0.62)
            for r_idx, (mid_bp, aa) in enumerate(tr.aligned_residues):
                x0 = (mid_bp - 1.0 - layout.x_start) / span * layout.plot_width
                x1 = (mid_bp + 2.0 - layout.x_start) / span * layout.plot_width
                cx0 = max(0.0, x0)
                cx1 = min(layout.plot_width, x1)
                if cx1 > cx0:
                    ax.add_patch(
                        Rectangle(
                            (cx0, tr.rect.y0 + 0.015),
                            cx1 - cx0,
                            tr.rect.height - 0.03,
                            facecolor=tint_even if (r_idx % 2 == 0) else tint_odd,
                            edgecolor="none",
                            zorder=2.0,
                        )
                    )
                cx = (mid_bp + 0.5 - layout.x_start) / span * layout.plot_width
                if 0.02 <= cx <= layout.plot_width - 0.02:
                    ax.text(
                        cx,
                        tr.y_center,
                        aa,
                        ha="center",
                        va="center",
                        fontsize=aa_fs,
                        fontfamily=_MONO_FONT_FAMILY,
                        fontweight="bold",
                        color=text_col,
                        zorder=3.5,
                    )
    else:
        # Wrapped monospace mode.
        mono_fs = _MONO_FONT_SIZE_PT
        y_top = layout.sequence_nt_y
        dna_text = "\n".join(layout.sequence_lines)
        ax.text(
            _SEQ_TEXT_X_IN,
            y_top,
            dna_text,
            ha="left",
            va="top",
            fontsize=mono_fs,
            fontfamily=_MONO_FONT_FAMILY,
            color="#1e293b",
            linespacing=1.22,
            zorder=3.5,
        )
        for tr in layout.translation_tracks:
            if tr.rect is None:
                continue
            ax.text(
                _SEQ_TEXT_X_IN,
                tr.y_center,
                "\n".join(tr.wrapped_lines),
                ha="left",
                va="top",
                fontsize=mono_fs,
                fontfamily=_MONO_FONT_FAMILY,
                color=darken_color(tr.color, 0.62),
                linespacing=1.22,
                zorder=3.5,
            )


def _draw_panel(ax: plt.Axes, layout: PanelLayout, config: Config) -> None:
    ax.set_xlim(0.0, layout.plot_width)
    ax.set_ylim(0.0, layout.panel_height)
    ax.set_axis_off()

    # Subtle highlight band for the next zoom level region.
    if layout.next_zoom_rect is not None:
        zr = layout.next_zoom_rect
        ax.add_patch(
            Rectangle(
                (zr.x0, zr.y0),
                zr.width,
                zr.height,
                facecolor=lighten_color(_ZOOM_HIGHLIGHT_COLOR, 0.80),
                edgecolor=_ZOOM_HIGHLIGHT_COLOR,
                linewidth=1.0,
                linestyle="--",
                zorder=1,
            )
        )
        # Top bracket line for next zoom target.
        by = zr.y1 + 0.025
        ax.plot(
            [zr.x0, zr.x0, zr.x1, zr.x1],
            [zr.y1 - 0.015, by, by, zr.y1 - 0.015],
            color=_ZOOM_HIGHLIGHT_COLOR,
            linewidth=1.1,
            zorder=4,
        )

    # DNA backbone line and coordinate ruler ticks.
    ax.plot(
        [0.0, layout.plot_width],
        [layout.baseline_y, layout.baseline_y],
        color=_BACKBONE_COLOR,
        linewidth=1.6,
        solid_capstyle="butt",
        zorder=2,
    )

    if layout.level.show_coordinates:
        ticks = _compute_ticks(layout.x_start, layout.x_end, target_ticks=8)
        tick_y = 0.25
        ax.plot([0.0, layout.plot_width], [tick_y, tick_y], color="#cbd5e1", linewidth=0.75, zorder=1)
        for bp in ticks:
            tx = layout.bp_to_x(bp)
            if bp == layout.x_end:
                tx = layout.plot_width
            ax.plot([tx, tx], [tick_y, tick_y - 0.055], color=_AXIS_COLOR, linewidth=0.8, zorder=2)
            ha = "left" if tx < 0.12 else ("right" if tx > layout.plot_width - 0.12 else "center")
            ax.text(
                tx,
                tick_y - 0.08,
                f"{bp:,}",
                ha=ha,
                va="top",
                fontsize=max(6.8, config.font_size - 1.1),
                color=_AXIS_COLOR,
            )
        ax.text(
            layout.plot_width,
            tick_y + 0.03,
            f"{layout.unit_label}  ({layout.level.span:,} {layout.unit_label} window)",
            ha="right",
            va="bottom",
            fontsize=max(6.2, config.font_size - 1.8),
            color="#64748b",
        )

    # Panel header label on top left.
    header_parts = []
    if layout.level.label:
        header_parts.append(layout.level.label)
    else:
        header_parts.append(f"Panel {layout.index + 1}")
    header_parts.append(f"{layout.x_start:,}–{layout.x_end:,} {layout.unit_label}")
    ax.text(
        0.0,
        layout.panel_height - 0.06,
        "  |  ".join(header_parts),
        ha="left",
        va="top",
        fontsize=config.font_size + 1.1,
        fontweight="bold",
        color="#0f172a",
    )

    # Draw features then labels.
    _draw_sequence_band(ax, layout, config)
    for pf in layout.features:
        _draw_feature(ax, pf)
    for lbl in layout.labels:
        _draw_label(ax, lbl, config.font_size)


def _resolve_levels(features: Sequence[Feature], config: Config) -> tuple[ZoomLevel, ...]:
    if config.levels:
        return config.levels
    if isinstance(features, FeatureCollection) and features.length > 0:
        seq_len = features.length
        name = features.name or "Full sequence"
    else:
        seq_len = max((f.end for f in features), default=100)
        name = "Full sequence"
    return (ZoomLevel(start=1, end=seq_len, label=name),)


def merge_features_for_record(
    features: Sequence[Feature],
    config: Config,
    *,
    extra_features_path: str | Path | None = None,
) -> FeatureCollection | list[Feature]:
    """Merge record features with any features supplied in config or an external manifest file."""
    rec_name = features.name if isinstance(features, FeatureCollection) else ""
    seq_len = features.length if isinstance(features, FeatureCollection) else 0

    added: list[Feature] = []
    if config.features:
        added.extend(config.features)
    if config.features_by_record and rec_name:
        if rec_name in config.features_by_record:
            added.extend(config.features_by_record[rec_name])
        else:
            low = rec_name.lower()
            for key, entries in config.features_by_record.items():
                if key.lower() == low:
                    added.extend(entries)
                    break

    if extra_features_path is not None:
        flat_raw, by_rec_raw = _load_features_data(extra_features_path)
        if flat_raw:
            added.extend(parse_feature_entries(flat_raw))
        if by_rec_raw and rec_name:
            if rec_name in by_rec_raw:
                added.extend(parse_feature_entries(by_rec_raw[rec_name]))
            else:
                low = rec_name.lower()
                for key, entries in by_rec_raw.items():
                    if key.lower() == low:
                        added.extend(parse_feature_entries(entries))
                        break

    if seq_len > 0:
        for feat in added:
            if feat.end > seq_len:
                raise ValueError(
                    f"Feature {feat.label!r} coordinates {feat.start}..{feat.end} exceed "
                    f"sequence length {seq_len} for {rec_name or 'sequence'}."
                )

    if not added and config.molecule_type is None:
        return list(features) if not isinstance(features, FeatureCollection) else features

    combined = [*features, *added]
    if isinstance(features, FeatureCollection):
        return FeatureCollection(
            combined,
            length=features.length,
            name=features.name,
            description=features.description,
            topology=features.topology,
            sequence=features.sequence,
            molecule_type=config.molecule_type or features.molecule_type,
        )
    return combined


def _sanitize_filename(name: str, fallback: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", name.strip()).strip("._")
    return cleaned or fallback


def render(features: Sequence[Feature], config: Config | dict | None = None) -> Figure:
    """Render DNA or protein features with recursive local zoom into a Matplotlib Figure."""
    if config is None:
        cfg = Config()
    elif isinstance(config, Config):
        cfg = config
    else:
        cfg = config_from_dict(config)

    features = merge_features_for_record(features, cfg)
    levels = _resolve_levels(features, cfg)
    fig_width = max(6.0, cfg.width)
    left_margin = 0.55
    right_margin = 0.55
    plot_width = fig_width - left_margin - right_margin

    layouts: list[PanelLayout] = []
    for idx, level in enumerate(levels):
        next_zoom = levels[idx + 1] if idx + 1 < len(levels) else None
        layouts.append(
            layout_panel(
                features,
                cfg,
                level,
                index=idx,
                plot_width=plot_width,
                next_zoom=next_zoom,
            )
        )

    panel_gap = 0.40 if len(layouts) > 1 else 0.0
    title_h = 0.52 if (cfg.show_title and cfg.title) else 0.14
    legend_h = 0.48 if cfg.show_legend else 0.12
    top_pad = 0.16
    bottom_pad = 0.16

    total_panels_h = sum(ly.panel_height for ly in layouts) + panel_gap * max(0, len(layouts) - 1)
    fig_height = bottom_pad + legend_h + total_panels_h + title_h + top_pad

    with plt.rc_context(_SVG_RC):
        fig = Figure(figsize=(fig_width, fig_height), facecolor="white")

        if cfg.show_title and cfg.title:
            fig.text(
                left_margin / fig_width,
                1.0 - (top_pad + 0.05) / fig_height,
                cfg.title,
                ha="left",
                va="top",
                fontsize=cfg.font_size + 4.5,
                fontweight="bold",
                color="#0f172a",
            )

        # Position panels from top down.
        panel_axes: list[plt.Axes] = []
        panel_bottoms_in: list[float] = []
        y_cursor_in = fig_height - top_pad - title_h
        for ly in layouts:
            y_cursor_in -= ly.panel_height
            rect_frac = [
                left_margin / fig_width,
                y_cursor_in / fig_height,
                plot_width / fig_width,
                ly.panel_height / fig_height,
            ]
            ax = fig.add_axes(rect_frac)
            _draw_panel(ax, ly, cfg)
            panel_axes.append(ax)
            panel_bottoms_in.append(y_cursor_in)
            y_cursor_in -= panel_gap

        # Draw dashed connectors between panel k's zoom box and panel k+1's full span.
        for idx in range(len(layouts) - 1):
            upper = layouts[idx]
            lower = layouts[idx + 1]
            if upper.next_zoom_rect is None:
                continue
            zr = upper.next_zoom_rect
            upper_y_in = panel_bottoms_in[idx] + zr.y0
            lower_y_in = panel_bottoms_in[idx + 1] + lower.panel_height - 0.04
            for x_top_in, x_bot_in in ((zr.x0, 0.0), (zr.x1, lower.plot_width)):
                line = Line2D(
                    [(left_margin + x_top_in) / fig_width, (left_margin + x_bot_in) / fig_width],
                    [upper_y_in / fig_height, lower_y_in / fig_height],
                    transform=fig.transFigure,
                    color=_ZOOM_CONNECTOR_COLOR,
                    linewidth=0.95,
                    alpha=0.72,
                    linestyle=(0, (4, 3)),
                    zorder=0.5,
                    clip_on=False,
                )
                fig.add_artist(line)

        # Legend at the bottom showing feature types present in the rendered panels.
        if cfg.show_legend:
            seen_types: dict[str, str] = {}
            for ly in layouts:
                for pf in ly.features:
                    ftype = pf.feature.feature_type
                    if ftype not in seen_types:
                        seen_types[ftype] = resolve_feature_color(
                            ftype,
                            ftype,
                            type_overrides=cfg.colors,
                        )
            if seen_types:
                handles = [
                    Rectangle(
                        (0, 0),
                        1,
                        1,
                        facecolor=color,
                        edgecolor=darken_color(color),
                        linewidth=0.7,
                        label=ftype,
                    )
                    for ftype, color in seen_types.items()
                ]
                fig.legend(
                    handles=handles,
                    loc="lower center",
                    bbox_to_anchor=(0.5, bottom_pad / fig_height),
                    ncol=min(len(handles), 8),
                    frameon=False,
                    fontsize=max(7.0, cfg.font_size - 0.5),
                    handlelength=1.2,
                    handleheight=0.85,
                    columnspacing=1.35,
                )

    return fig


def save_svg(fig: Figure, path: str | Path) -> Path:
    """Save a Figure to a deterministic SVG (no timestamps, stable element IDs)."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    with plt.rc_context(_SVG_RC):
        fig.savefig(
            out,
            format="svg",
            facecolor="white",
            metadata={"Date": None, "Creator": "LocusLens"},
        )
    return out


def save_png(fig: Figure, path: str | Path, dpi: int = 200) -> Path:
    """Save a Figure to a crisp PNG file."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    with plt.rc_context(_SVG_RC):
        fig.savefig(out, format="png", dpi=dpi, facecolor="white")
    return out


def plot(
    input_path: str | Path,
    config_path: str | Path | None,
    out_path: str | Path,
    png: str | Path | None = None,
    *,
    record: str | int | None = None,
    molecule_type: str | None = None,
    features_path: str | Path | None = None,
) -> Path:
    """Load a DNA or protein sequence file and JSON config, render the map, and write SVG (and optional PNG)."""
    config = load_config(config_path)
    eff_mol = molecule_type if molecule_type is not None else config.molecule_type
    features = features_from_file(input_path, record=record, molecule_type=eff_mol)
    merged = merge_features_for_record(features, config, extra_features_path=features_path)
    render_cfg = replace(config, features=(), features_by_record={})
    fig = render(merged, render_cfg)
    svg_out = save_svg(fig, out_path)
    if png is not None:
        save_png(fig, png, dpi=config.dpi)
    return svg_out


def plot_all(
    input_path: str | Path,
    config_path: str | Path | None,
    out_dir: str | Path,
    *,
    png_dir: str | Path | None = None,
    molecule_type: str | None = None,
    features_path: str | Path | None = None,
) -> list[Path]:
    """Render every record in a single- or multi-record sequence file into ``out_dir``."""
    config = load_config(config_path)
    eff_mol = molecule_type if molecule_type is not None else config.molecule_type
    records = load_records(input_path, molecule_type=eff_mol)
    dest_dir = Path(out_dir)
    dest_dir.mkdir(parents=True, exist_ok=True)
    png_dest = Path(png_dir) if png_dir is not None else None
    if png_dest is not None:
        png_dest.mkdir(parents=True, exist_ok=True)

    render_cfg = replace(config, features=(), features_by_record={})
    used_stems: dict[str, int] = {}
    written: list[Path] = []
    for idx, rec in enumerate(records, start=1):
        base_stem = _sanitize_filename(rec.name, fallback=f"record_{idx}")
        count = used_stems.get(base_stem, 0) + 1
        used_stems[base_stem] = count
        stem = base_stem if count == 1 else f"{base_stem}_{count}"

        rec_features = merge_features_for_record(rec, config, extra_features_path=features_path)
        fig = render(rec_features, render_cfg)
        svg_path = save_svg(fig, dest_dir / f"{stem}.svg")
        if png_dest is not None:
            save_png(fig, png_dest / f"{stem}.png", dpi=config.dpi)
        written.append(svg_path)
    return written
