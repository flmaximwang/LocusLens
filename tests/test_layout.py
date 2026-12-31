from pathlib import Path

import pytest

from featurezoom import (
    Config,
    Feature,
    PanelLayout,
    PlacedFeature,
    PlacedLabel,
    Rect,
    ZoomLevel,
    assert_no_overlaps,
    features_from_genbank,
    layout_panel,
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
