from pathlib import Path

import pytest

from locuslens import Config, Feature, ZoomLevel, dedupe_features, features_from_genbank, layout_panel

DEMO_GB = Path(__file__).resolve().parent.parent / "examples" / "pbr322.gb"


def test_dedupe_overlap_keeps_longest_and_most_complete():
    short_dup = Feature(100, 300, "misc_feature", "KanR", strand=1, qualifiers={"label": ["KanR"]})
    long_rich = Feature(
        100,
        900,
        "CDS",
        "KanR",
        strand=1,
        qualifiers={"label": ["KanR"], "gene": ["aph"], "product": ["aminoglycoside phosphotransferase"]},
    )
    same_span_stub = Feature(100, 900, "gene", "kanr", strand=1, qualifiers={"gene": ["aph"]})
    disjoint_same_label = Feature(1500, 1700, "misc_feature", "KanR", strand=1, qualifiers={"label": ["KanR"]})

    kept, dropped = dedupe_features([short_dup, same_span_stub, long_rich, disjoint_same_label], mode=True)
    assert dropped == 2
    assert len(kept) == 2
    assert kept[0].feature_type == "CDS" and kept[0].end == 900
    assert kept[1].start == 1500


def test_dedupe_label_mode_drops_disjoint_duplicates():
    f1 = Feature(100, 500, "CDS", "GS_linker", strand=1)
    f2 = Feature(800, 1000, "misc_feature", "gs_linker", strand=1)
    kept, dropped = dedupe_features([f1, f2], mode="label")
    assert dropped == 1
    assert len(kept) == 1
    assert kept[0].start == 100


def test_dedupe_false_preserves_all():
    f1 = Feature(100, 500, "gene", "tet", strand=1)
    f2 = Feature(100, 500, "CDS", "tet", strand=1, qualifiers={"product": ["tetracycline resistance protein"]})
    kept, dropped = dedupe_features([f1, f2], mode=False)
    assert dropped == 0
    assert len(kept) == 2


def test_dedupe_invalid_mode_raises():
    with pytest.raises(ValueError, match="Unsupported dedupe mode"):
        dedupe_features([], mode="invalid")


def test_dedupe_real_pbr322_tet_and_bla():
    features = features_from_genbank(DEMO_GB)
    cfg = Config(width=16.0, dedupe=True)
    layout = layout_panel(features, cfg, ZoomLevel(1, features.length, label="full"), index=0, plot_width=14.9)
    assert layout.deduped_count > 0
    tet_feats = [pf.feature for pf in layout.features if pf.feature.label.lower() == "tet" and pf.feature.start == 86]
    assert len(tet_feats) == 1
    assert tet_feats[0].feature_type == "CDS"
