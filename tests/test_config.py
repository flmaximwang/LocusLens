import json

import pytest

from locuslens import load_config, parse_levels


def test_load_config_defaults_when_none():
    cfg = load_config(None)
    assert cfg.width == 16.0
    assert cfg.levels == ()
    assert cfg.colors == {}
    assert cfg.label_colors == {}


def test_load_config_from_json(tmp_path):
    cfg_file = tmp_path / "cfg.json"
    cfg_file.write_text(
        json.dumps(
            {
                "title": "Test map",
                "levels": [
                    {"start": 250, "end": 2540, "label": "cassette"},
                    {"start": 1541, "end": 1606, "label": "promoter_region"},
                ],
                "colors": {"CDS": "#0000ff"},
                "label_colors": {"T7 promoter": "#065f46"},
                "width": 12,
            }
        ),
        encoding="utf-8",
    )
    cfg = load_config(cfg_file)
    assert cfg.title == "Test map"
    assert cfg.width == 12.0
    assert len(cfg.levels) == 2
    assert cfg.levels[0].start == 250
    assert cfg.levels[0].end == 2540
    assert cfg.levels[1].label == "promoter_region"
    assert cfg.colors == {"CDS": "#0000ff"}
    assert cfg.label_colors == {"T7 promoter": "#065f46"}


def test_parse_levels_clamps_and_validates():
    levels = parse_levels([{"start": 0, "end": 9999, "label": "all"}], seq_length=5000)
    assert levels[0].start == 1
    assert levels[0].end == 5000

    with pytest.raises(ValueError):
        parse_levels([{"start": 500, "end": 100}])

    with pytest.raises(ValueError):
        parse_levels([{"start": 100}])


def test_parse_levels_visibility_and_sequence_fields():
    levels = parse_levels(
        [
            {
                "start": 100,
                "end": 200,
                "label": "zoom",
                "hide_labels": ["foo"],
                "min_length_fraction": 0.02,
                "max_length_fraction": 0.9,
                "show_sequence": "auto",
                "sequence_threshold_bp": 500,
                "show_protein": True,
            }
        ]
    )
    lvl = levels[0]
    assert lvl.hide_labels == ("foo",)
    assert lvl.min_length_fraction == 0.02
    assert lvl.max_length_fraction == 0.9
    assert lvl.show_sequence == "auto"
    assert lvl.sequence_threshold_bp == 500
    assert lvl.show_translation is True

    with pytest.raises(ValueError):
        parse_levels([{"start": 1, "end": 10, "min_length_fraction": 1.5}])

    with pytest.raises(ValueError):
        parse_levels([{"start": 1, "end": 10, "show_sequence": "maybe"}])
