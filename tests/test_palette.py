from featurezoom.palette import DEFAULT_TYPE_COLORS, resolve_feature_color


def test_auto_color_distinct_by_type():
    types = ["CDS", "promoter", "terminator", "rep_origin", "signal_peptide", "misc_feature", "protein_bind", "RBS"]
    colors = [resolve_feature_color(ftype, f"feat_{ftype}") for ftype in types]
    assert len(set(colors)) == len(types)
    for ftype, color in zip(types, colors):
        assert color == DEFAULT_TYPE_COLORS[ftype]


def test_unknown_type_deterministic_hash_color():
    c1 = resolve_feature_color("custom_domain_a", "A")
    c2 = resolve_feature_color("custom_domain_a", "B")
    c3 = resolve_feature_color("custom_domain_b", "B")
    assert c1 == c2
    assert c1.startswith("#") and len(c1) == 7
    assert c1 != c3


def test_type_and_label_overrides():
    type_ov = {"CDS": "#112233", "promoter": "#445566"}
    label_ov = {"T7 promoter": "#065f46"}

    assert resolve_feature_color("CDS", "KanR", type_overrides=type_ov) == "#112233"
    assert resolve_feature_color("promoter", "lacI promoter", type_overrides=type_ov, label_overrides=label_ov) == "#445566"
    assert resolve_feature_color("promoter", "T7 promoter", type_overrides=type_ov, label_overrides=label_ov) == "#065f46"
    assert resolve_feature_color("promoter", "t7 promoter", type_overrides=type_ov, label_overrides=label_ov) == "#065f46"
