import re
from pathlib import Path

import pytest

from locuslens import (
    Config,
    Feature,
    FeatureCollection,
    PanelLayout,
    PlacedFeature,
    PlacedLabel,
    Rect,
    ZoomLevel,
    assert_no_overlaps,
    features_from_genbank,
    filter_features_for_level,
    layout_panel,
    resolve_sequence_threshold_bp,
    should_show_sequence,
    wrap_label,
)

DEMO_GB = Path(__file__).resolve().parent.parent / "examples" / "pbr322.gb"


def test_wrap_label_spaces_and_underscores_never_midword():
    lines = wrap_label("vector_6xHis_after_inframe_stop", max_chars=15)
    assert len(lines) >= 2
    for line in lines:
        assert line
    # Rejoining tokens must preserve every character of the original label.
    assert "".join(line.replace(" ", "") for line in lines) == "vector_6xHis_after_inframe_stop"

    # A single long word without spaces or underscores is never split mid-word.
    long_word = "supercalifragilisticexpialidocious"
    assert wrap_label(long_word, max_chars=10) == (long_word,)

    spaced = wrap_label("T7 RNA polymerase promoter", max_chars=14)
    assert len(spaced) >= 2
    assert " ".join(spaced) == "T7 RNA polymerase promoter"


def test_dense_adjacent_features_all_placed_no_overlaps():
    # Ten touching short features right next to each other must all be kept and non-overlapping.
    feats = [
        Feature(start=100 + i * 5, end=104 + i * 5, feature_type="misc_feature", label=f"feat_{i:02d}", strand=1)
        for i in range(10)
    ]
    cfg = Config(width=12.0, font_size=8.5, max_label_chars=18)
    level = ZoomLevel(start=1, end=500, label="dense")
    layout = layout_panel(feats, cfg, level, index=0, plot_width=10.9)

    assert len(layout.features) == 10
    assert len(layout.labels) == 10
    assert_no_overlaps(layout)


def test_demo_adjacent_pbr322_promoters_and_tet_present():
    features = features_from_genbank(DEMO_GB)
    cfg = Config(width=16.0)
    full = layout_panel(features, cfg, ZoomLevel(start=1, end=features.length, label="full"), index=0, plot_width=14.9)
    labels = {lbl.placed_feature.feature.label for lbl in full.labels}
    assert "promoter P1 (6)" in labels
    assert "promoter P2 (6)" in labels
    assert "tet" in labels
    assert "bla" in labels
    assert_no_overlaps(full)

    tet_region = layout_panel(features, cfg, ZoomLevel(start=1, end=1350, label="tet_region"), index=1, plot_width=14.9)
    tet_labels = {lbl.placed_feature.feature.label for lbl in tet_region.labels}
    assert "promoter P1 (6)" in tet_labels
    assert "promoter P2 (6)" in tet_labels
    assert "tet" in tet_labels
    assert_no_overlaps(tet_region)


def test_assert_no_overlaps_detects_violations():
    f1 = Feature(start=1, end=10, feature_type="CDS", label="A", strand=1)
    f2 = Feature(start=5, end=15, feature_type="CDS", label="B", strand=1)
    pf1 = PlacedFeature(f1, "#2563eb", "#111111", Rect(0.0, 1.0, 2.0, 1.3), 0, 1, 10, 1.0, False)
    pf2 = PlacedFeature(f2, "#2563eb", "#111111", Rect(1.5, 1.0, 3.0, 1.3), 0, 5, 15, 2.25, False)

    bad_lane = PanelLayout(
        level=ZoomLevel(1, 20),
        index=0,
        plot_width=5.0,
        panel_height=3.0,
        baseline_y=1.0,
        features=[pf1, pf2],
        labels=[],
        feature_lanes=1,
        above_rows=0,
        below_rows=0,
        x_start=1,
        x_end=20,
    )
    with pytest.raises(AssertionError, match="feature overlap"):
        assert_no_overlaps(bad_lane)

    lbl1 = PlacedLabel(pf1, "A", ("A",), Rect(0.5, 2.0, 1.5, 2.3), "above", 0, 1.0, 1.3, "#000000")
    lbl2 = PlacedLabel(pf2, "B", ("B",), Rect(1.0, 2.0, 2.0, 2.3), "above", 0, 2.25, 1.3, "#000000")
    bad_labels = PanelLayout(
        level=ZoomLevel(1, 20),
        index=0,
        plot_width=5.0,
        panel_height=3.0,
        baseline_y=1.0,
        features=[pf1],
        labels=[lbl1, lbl2],
        feature_lanes=1,
        above_rows=1,
        below_rows=0,
        x_start=1,
        x_end=20,
    )
    with pytest.raises(AssertionError, match="label overlap"):
        assert_no_overlaps(bad_labels)

    lbl_cover = PlacedLabel(pf1, "A", ("A",), Rect(0.5, 1.1, 1.5, 1.4), "above", 0, 1.0, 1.3, "#000000")
    bad_cover = PanelLayout(
        level=ZoomLevel(1, 20),
        index=0,
        plot_width=5.0,
        panel_height=3.0,
        baseline_y=1.0,
        features=[pf1],
        labels=[lbl_cover],
        feature_lanes=1,
        above_rows=1,
        below_rows=0,
        x_start=1,
        x_end=20,
    )
    with pytest.raises(AssertionError, match="overlaps feature"):
        assert_no_overlaps(bad_cover)


def test_per_level_hide_labels_and_length_fraction_filter():
    features = features_from_genbank(DEMO_GB)
    cfg = Config(width=16.0)

    lvl_hidden = ZoomLevel(start=1, end=1350, label="hide_one", hide_labels=("promoter P1 (6)",))
    lvl_plain = ZoomLevel(start=1, end=1350, label="plain")

    labels_hidden = {f.label for f in filter_features_for_level(features, cfg, lvl_hidden)}
    labels_plain = {f.label for f in filter_features_for_level(features, cfg, lvl_plain)}
    assert "promoter P1 (6)" not in labels_hidden
    assert "promoter P2 (6)" in labels_hidden
    # Other level unaffected
    assert "promoter P1 (6)" in labels_plain

    # min_length_fraction drops tiny features on that level only
    lvl_min = ZoomLevel(start=1, end=4361, label="filtered", min_length_fraction=0.05)
    filtered = filter_features_for_level(features, cfg, lvl_min)
    filtered_labels = {f.label for f in filtered}
    assert "tet" in filtered_labels
    assert "promoter P1 (6)" not in filtered_labels  # 7/4361 < 0.05

    # max_length_fraction drops spanning background features on that level only
    lvl_max = ZoomLevel(start=200, end=300, label="inside_tet", max_length_fraction=0.9)
    linker_filtered = filter_features_for_level(features, cfg, lvl_max)
    linker_labels = {f.label for f in linker_filtered}
    assert "tet" not in linker_labels  # spans 100% of window


def test_sequence_auto_threshold_and_translation_layout():
    features = features_from_genbank(DEMO_GB)
    cfg = Config(width=16.0, show_sequence="auto")

    # Auto threshold scales with plot width (14.9 * 60 = 894 bp)
    lvl_big = ZoomLevel(start=1, end=4361, label="big")
    lvl_small = ZoomLevel(start=20, end=145, label="small", show_translation=True)

    thresh = resolve_sequence_threshold_bp(14.9, cfg, lvl_big)
    assert thresh == round(14.9 * 60)
    assert not should_show_sequence(cfg, lvl_big, 14.9, bool(features.sequence))
    assert should_show_sequence(cfg, lvl_small, 14.9, bool(features.sequence))
    assert not should_show_sequence(cfg, ZoomLevel(20, 145, show_sequence=False), 14.9, bool(features.sequence))
    assert should_show_sequence(cfg, ZoomLevel(1, 1200, show_sequence=True), 14.9, bool(features.sequence))

    big_layout = layout_panel(features, cfg, lvl_big, index=0, plot_width=14.9)
    assert not big_layout.sequence_shown
    assert big_layout.sequence_band_rect is None
    assert_no_overlaps(big_layout)

    small_layout = layout_panel(features, cfg, lvl_small, index=1, plot_width=14.9)
    assert small_layout.sequence_shown
    assert small_layout.sequence_mode == "aligned"
    assert len(small_layout.sequence_slice) == 126
    assert small_layout.sequence_band_rect is not None
    assert len(small_layout.translation_tracks) >= 1
    assert_no_overlaps(small_layout)

    # Medium window triggers wrapped mode cleanly with no overlaps
    lvl_med = ZoomLevel(start=1, end=360, label="medium", show_translation=True)
    med_layout = layout_panel(features, cfg, lvl_med, index=2, plot_width=14.9)
    assert med_layout.sequence_shown
    assert med_layout.sequence_mode == "wrapped"
    assert len(med_layout.sequence_lines) >= 2
    assert_no_overlaps(med_layout)


_MONO_CHAR_W_IN = 6.4 * 0.62 / 72.0
_SEQ_X0_IN = 0.08
_SEQ_RIGHT_PAD_IN = 0.08
_LONG_SEQ: str | None = None


def _wrapped_construct(label: str = "target_expression_cassette") -> FeatureCollection:
    global _LONG_SEQ
    if _LONG_SEQ is None:
        seq = ("ACGTGCTAGTC" * 100110)[:1001100]
        _LONG_SEQ = seq[:352] + "ATGAAATATCTGTT" + seq[367:]
    seq = _LONG_SEQ
    feats = [
        Feature(1, 657, "CDS", label, 1),
        Feature(100, 290, "CDS", "Cytc4_3-190", 1),
        Feature(640, 657, "misc_feature", "stop_codon_TAA", 0),
        Feature(999100, 1000500, "CDS", "large_coord_cds", 1),
    ]
    return FeatureCollection(feats, length=len(seq), sequence=seq, name="construct")


@pytest.mark.parametrize("width", [6.0, 8.0, 10.0, 12.0, 16.0])
@pytest.mark.parametrize(
    ("start", "end"),
    [
        (353, 1012),
        (1, 2000),
        (999000, 1001000),
    ],
)
def test_wrapped_sequence_lines_fit_panel_at_all_widths(width, start, end):
    features = _wrapped_construct()
    cfg = Config(width=width)
    plot_width = width - 1.1
    level = ZoomLevel(
        start=start,
        end=end,
        label="zoom",
        show_sequence=True,
        show_translation=True,
    )
    layout = layout_panel(features, cfg, level, index=0, plot_width=plot_width)

    assert layout.sequence_shown
    assert layout.sequence_mode == "wrapped"
    assert layout.sequence_lines
    limit = plot_width - _SEQ_RIGHT_PAD_IN
    for line in layout.sequence_lines:
        # DNA lines carry both coordinate prefix and suffix.
        assert line[:6].strip().replace(",", "").isdigit()
        assert _SEQ_X0_IN + len(line) * _MONO_CHAR_W_IN <= limit + 1e-9
    for track in layout.translation_tracks:
        assert track.wrapped_lines
        for line in track.wrapped_lines:
            assert _SEQ_X0_IN + len(line) * _MONO_CHAR_W_IN <= limit + 1e-9
    assert_no_overlaps(layout)


_WRAPPED_ROW_RE = re.compile(r"^(\s*\d[\d,]*)\s\s(\S+)\s\s(\d[\d,]*\s*)$")


def _wrapped_table_rows(lines) -> list[tuple[str, str, str]]:
    """Parse wrapped coordinate/sequence/coordinate rows (skipping label headers)."""
    rows: list[tuple[str, str, str]] = []
    for line in lines:
        match = _WRAPPED_ROW_RE.match(line)
        if match:
            rows.append(match.groups())
    return rows


@pytest.mark.parametrize("width", [8.0, 12.0, 16.0])
def test_wrapped_translation_rows_align_columns_with_dna_lines(width):
    features = _wrapped_construct()
    cfg = Config(width=width)
    plot_width = width - 1.1
    level = ZoomLevel(
        start=353,
        end=1012,
        label="zoom",
        show_sequence=True,
        show_translation=True,
    )
    layout = layout_panel(features, cfg, level, index=0, plot_width=plot_width)
    assert layout.sequence_mode == "wrapped"
    assert layout.translation_tracks

    dna_rows = _wrapped_table_rows(layout.sequence_lines)
    assert dna_rows
    dna_gutter = len(dna_rows[0][0])
    dna_chunk_len = len(dna_rows[0][1])
    dna_seq_start = dna_gutter + 2
    dna_seq_end = dna_seq_start + dna_chunk_len
    dna_right_start = dna_seq_end + 2
    full_dna_len = len(layout.sequence_lines[0])

    for track in layout.translation_tracks:
        lines = track.wrapped_lines
        assert len(lines) >= 2
        header = lines[0]
        assert "AA" in header and "–" in header
        assert track.feature.label[:1] in header

        rows = _wrapped_table_rows(lines[1:])
        assert rows
        for left, seg, right in rows:
            # Left gutter (AA start index) aligns with the DNA bp coordinate gutter.
            assert len(left) == dna_gutter
            assert left.strip().isdigit()
            # AA sequence occupies the same columns as the DNA sequence.
            assert dna_seq_start == len(left) + 2
            assert dna_seq_end - dna_seq_start >= len(seg)
            # Right gutter (AA end index) starts right after the segment, matching DNA rows.
            assert right.strip().isdigit()
            line_len = len(left) + 2 + len(seg) + 2 + len(right)
            assert line_len <= full_dna_len
            # Full rows match the DNA row width exactly on both sides.
            if len(seg) == dna_chunk_len:
                assert dna_right_start == len(left) + 2 + len(seg) + 2
                assert line_len == full_dna_len
        assert all(
            _SEQ_X0_IN + len(line) * _MONO_CHAR_W_IN <= plot_width - _SEQ_RIGHT_PAD_IN + 1e-9
            for line in lines
        )
    assert_no_overlaps(layout)


def test_wrapped_translation_line_with_long_label_stays_inside_panel():
    long_label = "target_expression_cassette_with_extra_long_descriptor"
    features = _wrapped_construct(label=long_label)
    cfg = Config(width=16.0)
    plot_width = 14.9
    level = ZoomLevel(
        start=1,
        end=660,
        label="zoom",
        show_sequence=True,
        show_translation=True,
    )
    layout = layout_panel(features, cfg, level, index=0, plot_width=plot_width)
    tracks = [t for t in layout.translation_tracks if t.feature.label == long_label]
    assert tracks
    assert len(tracks[0].wrapped_lines) >= 2

    limit = plot_width - _SEQ_RIGHT_PAD_IN
    header = tracks[0].wrapped_lines[0]
    assert header.startswith(long_label)
    assert "AA" in header
    rows = _wrapped_table_rows(tracks[0].wrapped_lines[1:])
    assert rows
    for line in tracks[0].wrapped_lines:
        assert _SEQ_X0_IN + len(line) * _MONO_CHAR_W_IN <= limit + 1e-9
    assert_no_overlaps(layout)


def test_wrapped_translation_truncates_extreme_label_to_fit_panel():
    huge_label = "extremely_long_cds_label_" * 20
    features = _wrapped_construct(label=huge_label)
    cfg = Config(width=16.0)
    plot_width = 14.9
    level = ZoomLevel(
        start=1,
        end=660,
        label="zoom",
        show_sequence=True,
        show_translation=True,
    )
    layout = layout_panel(features, cfg, level, index=0, plot_width=plot_width)
    tracks = [t for t in layout.translation_tracks if t.feature.label == huge_label]
    assert tracks
    limit = plot_width - _SEQ_RIGHT_PAD_IN
    header = tracks[0].wrapped_lines[0]
    assert "…" in header
    assert _SEQ_X0_IN + len(header) * _MONO_CHAR_W_IN <= limit + 1e-9
    assert _wrapped_table_rows(tracks[0].wrapped_lines[1:])
    for line in tracks[0].wrapped_lines:
        assert _SEQ_X0_IN + len(line) * _MONO_CHAR_W_IN <= limit + 1e-9
    assert_no_overlaps(layout)


def test_dna_wrap_accounts_for_growing_coordinate_fields():
    features = _wrapped_construct()
    cfg = Config(width=8.0)
    plot_width = 6.9
    small = layout_panel(
        features,
        cfg,
        ZoomLevel(start=353, end=1012, show_sequence=True, show_translation=False),
        index=0,
        plot_width=plot_width,
    )
    huge = layout_panel(
        features,
        cfg,
        ZoomLevel(start=999000, end=1001000, show_sequence=True, show_translation=False),
        index=0,
        plot_width=plot_width,
    )
    assert huge.sequence_lines
    assert huge.sequence_lines[0].startswith("999,000") or huge.sequence_lines[0].lstrip().startswith("999,000")
    assert _SEQ_X0_IN + len(huge.sequence_lines[0]) * _MONO_CHAR_W_IN <= plot_width - _SEQ_RIGHT_PAD_IN + 1e-9
    assert len(huge.sequence_lines[0]) > 0
    assert len(small.sequence_lines) > 0
    assert_no_overlaps(small)
    assert_no_overlaps(huge)
