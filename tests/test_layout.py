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

DEMO_GB = Path(__file__).resolve().parent.parent / "examples" / "annotated.gb"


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


def test_demo_adjacent_t7_lac_operator_laci_promoter_present():
    features = features_from_genbank(DEMO_GB)
    cfg = Config(width=16.0)
    full = layout_panel(features, cfg, ZoomLevel(start=1, end=features.length, label="full"), index=0, plot_width=14.9)
    labels = {lbl.placed_feature.feature.label for lbl in full.labels}
    assert "T7 promoter" in labels
    assert "lac operator" in labels
    assert "lacI promoter" in labels
    assert_no_overlaps(full)

    cassette = layout_panel(features, cfg, ZoomLevel(start=240, end=2560, label="cassette"), index=1, plot_width=14.9)
    cassette_labels = {lbl.placed_feature.feature.label for lbl in cassette.labels}
    assert "T7 promoter" in cassette_labels
    assert "lac operator" in cassette_labels
    assert_no_overlaps(cassette)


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

    lvl_hidden = ZoomLevel(start=240, end=2560, label="hide_one", hide_labels=("lac operator",))
    lvl_plain = ZoomLevel(start=240, end=2560, label="plain")

    labels_hidden = {f.label for f in filter_features_for_level(features, cfg, lvl_hidden)}
    labels_plain = {f.label for f in filter_features_for_level(features, cfg, lvl_plain)}
    assert "lac operator" not in labels_hidden
    assert "T7 promoter" in labels_hidden
    # Other level unaffected
    assert "lac operator" in labels_plain

    # min_length_fraction drops tiny features on that level only
    lvl_min = ZoomLevel(start=1, end=7267, label="filtered", min_length_fraction=0.05)
    filtered = filter_features_for_level(features, cfg, lvl_min)
    filtered_labels = {f.label for f in filtered}
    assert "target_expression_cassette" in filtered_labels
    assert "T7 promoter" not in filtered_labels  # 19/7267 < 0.05

    # max_length_fraction drops spanning background features on that level only
    lvl_max = ZoomLevel(start=1530, end=1620, label="linker", max_length_fraction=0.9)
    linker_filtered = filter_features_for_level(features, cfg, lvl_max)
    linker_labels = {f.label for f in linker_filtered}
    assert "target_expression_cassette" not in linker_labels  # spans 100% of window
    assert "10xHis" in linker_labels


def test_sequence_auto_threshold_and_translation_layout():
    features = features_from_genbank(DEMO_GB)
    cfg = Config(width=16.0, show_sequence="auto")

    # Auto threshold scales with plot width (14.9 * 60 = 894 bp)
    lvl_big = ZoomLevel(start=1, end=7267, label="big")
    lvl_small = ZoomLevel(start=1530, end=1620, label="small", show_translation=True)

    thresh = resolve_sequence_threshold_bp(14.9, cfg, lvl_big)
    assert thresh == round(14.9 * 60)
    assert not should_show_sequence(cfg, lvl_big, 14.9, bool(features.sequence))
    assert should_show_sequence(cfg, lvl_small, 14.9, bool(features.sequence))
    assert not should_show_sequence(cfg, ZoomLevel(1530, 1620, show_sequence=False), 14.9, bool(features.sequence))
    assert should_show_sequence(cfg, ZoomLevel(1, 1200, show_sequence=True), 14.9, bool(features.sequence))

    big_layout = layout_panel(features, cfg, lvl_big, index=0, plot_width=14.9)
    assert not big_layout.sequence_shown
    assert big_layout.sequence_band_rect is None
    assert_no_overlaps(big_layout)

    small_layout = layout_panel(features, cfg, lvl_small, index=1, plot_width=14.9)
    assert small_layout.sequence_shown
    assert small_layout.sequence_mode == "aligned"
    assert len(small_layout.sequence_slice) == 91
    assert small_layout.sequence_band_rect is not None
    assert len(small_layout.translation_tracks) >= 1
    assert_no_overlaps(small_layout)

    # Medium window triggers wrapped mode cleanly with no overlaps
    lvl_med = ZoomLevel(start=240, end=600, label="medium", show_translation=True)
    med_layout = layout_panel(features, cfg, lvl_med, index=2, plot_width=14.9)
    assert med_layout.sequence_shown
    assert med_layout.sequence_mode == "wrapped"
    assert len(med_layout.sequence_lines) >= 2
    assert_no_overlaps(med_layout)
