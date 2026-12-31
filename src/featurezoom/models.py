from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Iterable


@dataclass(frozen=True)
class Feature:
    """A single annotated DNA feature using 1-based inclusive coordinates."""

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
    ) -> None:
        super().__init__(features)
        if length is None:
            length = max((feat.end for feat in self), default=0)
        self.length = length
        self.name = name
        self.description = description
        self.topology = topology


@dataclass(frozen=True)
class ZoomLevel:
    """One panel view range using 1-based inclusive coordinates."""

    start: int
    end: int
    label: str = ""
    only_labels: tuple[str, ...] | None = None
    drop_labels: tuple[str, ...] = ()
    max_label_chars: int | None = None
    show_coordinates: bool = True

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
    width: float = 16.0
    dpi: int = 200
    font_size: float = 8.5
    max_label_chars: int = 20
    show_coords_in_labels: bool = False
    show_legend: bool = True
    show_title: bool = True
    drop_source: bool = True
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

    def bp_to_x(self, bp: float) -> float:
        span = max(1.0, float(self.x_end - self.x_start + 1))
        return (bp - self.x_start) / span * self.plot_width

    def bp_end_to_x(self, bp: float) -> float:
        span = max(1.0, float(self.x_end - self.x_start + 1))
        return (bp - self.x_start + 1.0) / span * self.plot_width
