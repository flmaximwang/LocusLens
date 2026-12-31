from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Mapping, Sequence

from .models import Config, ZoomLevel


def parse_levels(
    raw_levels: Sequence[Mapping[str, Any]] | None,
    seq_length: int | None = None,
) -> tuple[ZoomLevel, ...]:
    """Parse a JSON ``levels`` list into validated :class:`ZoomLevel` objects.

    If ``raw_levels`` is empty or ``None``, returns an empty tuple (the renderer
    will show a single full-sequence overview panel).
    """
    if not raw_levels:
        return ()

    parsed: list[ZoomLevel] = []
    for idx, entry in enumerate(raw_levels):
        if not isinstance(entry, Mapping):
            raise ValueError(f"levels[{idx}] must be a JSON object, got {type(entry).__name__}")
        if "start" not in entry or "end" not in entry:
            raise ValueError(f"levels[{idx}] must include 'start' and 'end'")

        start = int(entry["start"])
        end = int(entry["end"])
        if start > end:
            raise ValueError(f"levels[{idx}] start ({start}) must be <= end ({end})")
        if start < 1:
            start = 1
        if seq_length is not None and seq_length > 0:
            end = min(end, seq_length)
            if start > seq_length:
                raise ValueError(
                    f"levels[{idx}] start ({start}) exceeds sequence length ({seq_length})"
                )

        only_raw = entry.get("only_labels")
        only_labels = tuple(str(item) for item in only_raw) if only_raw is not None else None
        drop_raw = entry.get("drop_labels", ())
        drop_labels = tuple(str(item) for item in drop_raw)
        max_chars = entry.get("max_label_chars")
        parsed.append(
            ZoomLevel(
                start=start,
                end=end,
                label=str(entry.get("label", "")),
                only_labels=only_labels,
                drop_labels=drop_labels,
                max_label_chars=int(max_chars) if max_chars is not None else None,
                show_coordinates=bool(entry.get("show_coordinates", True)),
            )
        )
    return tuple(parsed)


def config_from_dict(data: Mapping[str, Any] | None) -> Config:
    """Build a :class:`Config` from a mapping, filling defaults for missing keys."""
    if data is None:
        return Config()
    raw = dict(data)
    only_raw = raw.get("only_labels")
    only_labels = tuple(str(item) for item in only_raw) if only_raw is not None else None
    drop_raw = raw.get("drop_labels", ())
    drop_labels = tuple(str(item) for item in drop_raw)
    colors = {str(k): str(v) for k, v in dict(raw.get("colors", {})).items()}
    label_colors = {str(k): str(v) for k, v in dict(raw.get("label_colors", {})).items()}
    return Config(
        title=str(raw.get("title", "")),
        levels=parse_levels(raw.get("levels")),
        colors=colors,
        label_colors=label_colors,
        only_labels=only_labels,
        drop_labels=drop_labels,
        width=float(raw.get("width", 16.0)),
        dpi=int(raw.get("dpi", 200)),
        font_size=float(raw.get("font_size", 8.5)),
        max_label_chars=int(raw.get("max_label_chars", 20)),
        show_coords_in_labels=bool(raw.get("show_coords_in_labels", False)),
        show_legend=bool(raw.get("show_legend", True)),
        show_title=bool(raw.get("show_title", True)),
        drop_source=bool(raw.get("drop_source", True)),
        raw=raw,
    )


def load_config(path: str | Path | None) -> Config:
    """Load a JSON configuration file into a :class:`Config` object.

    If ``path`` is ``None``, returns the default configuration.
    """
    if path is None:
        return Config()
    cfg_path = Path(path)
    with cfg_path.open("r", encoding="utf-8") as handle:
        data = json.load(handle)
    if not isinstance(data, Mapping):
        raise ValueError(f"Config file {cfg_path} must contain a JSON object")
    return config_from_dict(data)
