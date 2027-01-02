from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Iterable


@dataclass(frozen=True)
class Feature:
    """A single annotated sequence feature using 1-based inclusive coordinates."""

    start: int
    end: int
    feature_type: str
    label: str
    strand: int = 0
    qualifiers: dict[str, list[str]] = field(default_factory=dict)
    is_wrapped: bool = False

    @property
    def length(self) -> int:
        return max(0, self.end - self.start + 1)


def normalize_molecule_type(value: str | None) -> str:
    if value is None:
        return "dna"
    lower = str(value).strip().lower()
    if lower in ("dna", "rna", "nucl", "nucleotide", "nucleic", "ss-dna", "ds-dna"):
        return "dna"
    if lower in ("protein", "prot", "aa", "peptide", "polypeptide"):
        return "protein"
    raise ValueError(f"Unsupported molecule_type: {value!r} (expected 'dna' or 'protein')")


class FeatureCollection(list[Feature]):
    """A list of Feature objects carrying source sequence metadata."""

    def __init__(
        self,
        features: Iterable[Feature] = (),
        *,
        length: int | None = None,
        name: str = "",
        description: str = "",
        topology: str = "linear",
        sequence: str = "",
        molecule_type: str = "dna",
    ) -> None:
        super().__init__(features)
        if length is None:
            length = len(sequence) if sequence else max((feat.end for feat in self), default=0)
        self.length = length
        self.name = name
        self.description = description
        self.topology = topology
        self.sequence = sequence
        self.molecule_type = normalize_molecule_type(molecule_type)

    @property
    def is_protein(self) -> bool:
        return self.molecule_type == "protein"

    @property
    def unit_label(self) -> str:
        return "aa" if self.is_protein else "bp"


@dataclass(frozen=True)
class ZoomLevel:
    """One panel view range using 1-based inclusive coordinates."""

    start: int
    end: int
    label: str = ""
    only_labels: tuple[str, ...] | None = None
    drop_labels: tuple[str, ...] = ()
    hide_labels: tuple[str, ...] = ()
    min_length_fraction: float | None = None
    max_length_fraction: float | None = None
    max_label_chars: int | None = None
    show_coordinates: bool = True
    show_sequence: bool | str | None = None
    sequence_threshold_bp: int | None = None
    show_translation: bool | None = None
    dedupe: bool | str | None = None

    @property
    def span(self) -> int:
        return max(1, self.end - self.start + 1)


@dataclass(frozen=True)
class Config:
    """Rendering configuration loaded from JSON or built programmatically."""

    title: str = ""
    levels: tuple[ZoomLevel, ...] = ()
    colors: dict[str, str] = field(default_factory=dict)
    label_colors: dict[str, str] = field(default_factory=dict)
    only_labels: tuple[str, ...] | None = None
    drop_labels: tuple[str, ...] = ()
    hide_labels: tuple[str, ...] = ()
    min_length_fraction: float | None = None
    max_length_fraction: float | None = None
    width: float = 16.0
    dpi: int = 200
    font_size: float = 8.5
    max_label_chars: int = 20
    show_coords_in_labels: bool = False
    show_legend: bool = True
    show_title: bool = True
    drop_source: bool = True
    show_sequence: bool | str = "auto"
    sequence_threshold_bp: int | None = None
    show_translation: bool | None = None
    dedupe: bool | str = True
    molecule_type: str | None = None
    features: tuple[Feature, ...] = ()
    features_by_record: dict[str, tuple[Feature, ...]] = field(default_factory=dict)
    raw: dict[str, Any] = field(default_factory=dict, repr=False)


@dataclass(frozen=True)
class Rect:
    """Axis-aligned rectangle in panel inch coordinates (x left->right, y bottom->top)."""

    x0: float
    y0: float
    x1: float
    y1: float

    @property
    def width(self) -> float:
        return self.x1 - self.x0

    @property
    def height(self) -> float:
        return self.y1 - self.y0

    @property
    def cx(self) -> float:
        return 0.5 * (self.x0 + self.x1)

    @property
    def cy(self) -> float:
        return 0.5 * (self.y0 + self.y1)

    def overlaps(self, other: Rect, eps: float = 1e-4) -> bool:
        return (
            self.x0 < other.x1 - eps
            and self.x1 > other.x0 + eps
            and self.y0 < other.y1 - eps
            and self.y1 > other.y0 + eps
        )


@dataclass(frozen=True)
class PlacedFeature:
    """Geometry of a drawn feature box in panel inch coordinates."""

    feature: Feature
    color: str
    border_color: str
    rect: Rect
    lane: int
    visible_start: int
    visible_end: int
    anchor_x: float
    is_short: bool
    clipped_left: bool = False
    clipped_right: bool = False


@dataclass(frozen=True)
class PlacedLabel:
    """Geometry of a placed feature label in panel inch coordinates."""

    placed_feature: PlacedFeature
    text: str
    lines: tuple[str, ...]
    rect: Rect
    side: str  # "above" or "below"
    row: int
    anchor_x: float
    anchor_y: float
    text_color: str


@dataclass(frozen=True)
class TranslationTrack:
    """Prepared amino-acid translation track for one CDS feature."""

    feature: Feature
    color: str
    mode: str  # "aligned" or "wrapped"
    # Aligned entries: (codon_mid_bp, aa_char)
    aligned_residues: tuple[tuple[float, str], ...] = ()
    # Wrapped lines: monospace lines (CDS label header, then aligned AA-index rows)
    wrapped_lines: tuple[str, ...] = ()
    y_center: float = 0.0
    rect: Rect | None = None


@dataclass
class PanelLayout:
    """Complete computed geometry for a single zoom panel in inch coordinates."""

    level: ZoomLevel
    index: int
    plot_width: float
    panel_height: float
    baseline_y: float
    features: list[PlacedFeature]
    labels: list[PlacedLabel]
    feature_lanes: int
    above_rows: int
    below_rows: int
    x_start: int
    x_end: int
    next_zoom: tuple[int, int] | None = None
    next_zoom_label: str = ""
    next_zoom_rect: Rect | None = None
    sequence_shown: bool = False
    sequence_mode: str = "none"  # "none", "aligned", or "wrapped"
    sequence_slice: str = ""
    sequence_lines: tuple[str, ...] = ()
    sequence_band_rect: Rect | None = None
    sequence_nt_y: float = 0.0
    translation_tracks: list[TranslationTrack] = field(default_factory=list)
    deduped_count: int = 0
    molecule_type: str = "dna"

    @property
    def is_protein(self) -> bool:
        return self.molecule_type == "protein"

    @property
    def unit_label(self) -> str:
        return "aa" if self.is_protein else "bp"

    def bp_to_x(self, bp: float) -> float:
        span = max(1.0, float(self.x_end - self.x_start + 1))
        return (bp - self.x_start) / span * self.plot_width

    def bp_end_to_x(self, bp: float) -> float:
        span = max(1.0, float(self.x_end - self.x_start + 1))
        return (bp - self.x_start + 1.0) / span * self.plot_width
