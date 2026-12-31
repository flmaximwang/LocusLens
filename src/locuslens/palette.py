from __future__ import annotations

import colorsys
import hashlib
from typing import Mapping

from matplotlib import colors as mcolors

DEFAULT_TYPE_COLORS: dict[str, str] = {
    "CDS": "#2563eb",
    "promoter": "#059669",
    "terminator": "#dc2626",
    "rep_origin": "#d97706",
    "signal_peptide": "#7c3aed",
    "misc_feature": "#0891b2",
    "protein_bind": "#db2777",
    "RBS": "#65a30d",
    "gene": "#3b82f6",
    "regulatory": "#10b981",
    "misc_binding": "#be185d",
    "primer_bind": "#0d9488",
    "ncRNA": "#9333ea",
    "tRNA": "#6366f1",
    "rRNA": "#8b5cf6",
    "mat_peptide": "#0284c7",
    "sig_peptide": "#7c3aed",
    "transit_peptide": "#a855f7",
    "exon": "#1d4ed8",
    "intron": "#64748b",
    "mobile_element": "#ea580c",
    "repeat_region": "#ca8a04",
    "source": "#94a3b8",
    # Protein / GenPept feature types
    "Protein": "#0284c7",
    "Region": "#0891b2",
    "Domain": "#2563eb",
    "Site": "#dc2626",
    "Active_site": "#e11d48",
    "Binding": "#db2777",
    "Motif": "#d97706",
    "Signal": "#7c3aed",
    "Propeptide": "#8b5cf6",
    "Chain": "#0284c7",
    "Transmembrane": "#059669",
    "Helix": "#10b981",
    "Strand": "#14b8a6",
    "Coil": "#64748b",
    "Disulfide": "#ca8a04",
    "Bond": "#ca8a04",
    "Mod_res": "#9333ea",
    "Variant": "#ea580c",
    "Repeat": "#ca8a04",
}


def _fallback_color(feature_type: str) -> str:
    digest = hashlib.sha256(feature_type.encode("utf-8")).digest()
    hue = ((digest[0] << 8) | digest[1]) / 65536.0
    sat = 0.58 + (digest[2] / 255.0) * 0.22
    light = 0.42 + (digest[3] / 255.0) * 0.14
    r, g, b = colorsys.hls_to_rgb(hue, light, sat)
    return mcolors.to_hex((r, g, b))


def resolve_feature_color(
    feature_type: str,
    label: str,
    type_overrides: Mapping[str, str] | None = None,
    label_overrides: Mapping[str, str] | None = None,
) -> str:
    """Resolve a feature's fill color: label override > type override > default palette > hash."""
    if label_overrides:
        if label in label_overrides:
            return label_overrides[label]
        label_lower = label.lower()
        for key, value in label_overrides.items():
            if key.lower() == label_lower:
                return value

    if type_overrides:
        if feature_type in type_overrides:
            return type_overrides[feature_type]
        type_lower = feature_type.lower()
        for key, value in type_overrides.items():
            if key.lower() == type_lower:
                return value

    if feature_type in DEFAULT_TYPE_COLORS:
        return DEFAULT_TYPE_COLORS[feature_type]
    type_lower = feature_type.lower()
    for key, value in DEFAULT_TYPE_COLORS.items():
        if key.lower() == type_lower:
            return value

    return _fallback_color(feature_type)


def darken_color(hex_color: str, factor: float = 0.68) -> str:
    """Return a darker hex shade for crisp borders and leader lines."""
    r, g, b = mcolors.to_rgb(hex_color)
    return mcolors.to_hex((r * factor, g * factor, b * factor))


def lighten_color(hex_color: str, amount: float = 0.85) -> str:
    """Blend a color toward white for subtle highlight bands."""
    r, g, b = mcolors.to_rgb(hex_color)
    return mcolors.to_hex((
        r + (1.0 - r) * amount,
        g + (1.0 - g) * amount,
        b + (1.0 - b) * amount,
    ))


def label_text_color(hex_color: str) -> str:
    """Return a readable dark-tinted version of the feature color for label text."""
    r, g, b = mcolors.to_rgb(hex_color)
    luminance = 0.2126 * r + 0.7152 * g + 0.0722 * b
    if luminance > 0.42:
        return darken_color(hex_color, factor=0.58)
    return darken_color(hex_color, factor=0.82)
