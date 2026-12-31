"""LocusLens: publication-quality linear DNA feature maps with recursive local zoom and sequence display."""

from .config import config_from_dict, load_config, parse_levels
from .convert import UnsupportedFormatError, convert, dna_to_genbank
from .genbank import features_from_genbank
from .layout import (
    assert_no_overlaps,
    dedupe_features,
    filter_features_for_level,
    layout_panel,
    resolve_sequence_threshold_bp,
    should_show_sequence,
    wrap_label,
)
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
from .palette import DEFAULT_TYPE_COLORS, resolve_feature_color
from .render import plot, render, save_png, save_svg

__all__ = [
    "Config",
    "DEFAULT_TYPE_COLORS",
    "Feature",
    "FeatureCollection",
    "PanelLayout",
    "PlacedFeature",
    "PlacedLabel",
    "Rect",
    "TranslationTrack",
    "UnsupportedFormatError",
    "ZoomLevel",
    "assert_no_overlaps",
    "config_from_dict",
    "convert",
    "dedupe_features",
    "dna_to_genbank",
    "features_from_genbank",
    "filter_features_for_level",
    "layout_panel",
    "load_config",
    "parse_levels",
    "plot",
    "render",
    "resolve_feature_color",
    "resolve_sequence_threshold_bp",
    "save_png",
    "save_svg",
    "should_show_sequence",
    "wrap_label",
]
