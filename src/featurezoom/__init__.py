"""FeatureZoom: publication-quality linear DNA feature maps with recursive local zoom."""

from .config import config_from_dict, load_config, parse_levels
from .genbank import features_from_genbank
from .layout import assert_no_overlaps, layout_panel, wrap_label
from .models import (
    Config,
    Feature,
    FeatureCollection,
    PanelLayout,
    PlacedFeature,
    PlacedLabel,
    Rect,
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
    "ZoomLevel",
    "assert_no_overlaps",
    "config_from_dict",
    "features_from_genbank",
    "layout_panel",
    "load_config",
    "parse_levels",
    "plot",
    "render",
    "resolve_feature_color",
    "save_png",
    "save_svg",
    "wrap_label",
]
