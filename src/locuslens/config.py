from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Mapping, Sequence

from .models import Config, ZoomLevel


def _parse_show_sequence(value: Any, *, field_name: str = "show_sequence") -> bool | str | None:
    if value is None:
        return None
    if isinstance(value, bool):
        return value
    if isinstance(value, str):
        lower = value.strip().lower()
        if lower == "auto":
            return "auto"
        if lower in ("true", "yes", "1"):
            return True
        if lower in ("false", "no", "0"):
            return False
    raise ValueError(f"{field_name} must be true, false, or 'auto', got {value!r}")


def _parse_optional_fraction(value: Any, *, field_name: str) -> float | None:
    if value is None:
        return None
    frac = float(value)
    if frac < 0.0 or frac > 1.0:
        raise ValueError(f"{field_name} must be between 0.0 and 1.0, got {frac}")
    return frac


def _parse_dedupe(value: Any, *, field_name: str = "dedupe") -> bool | str | None:
    if value is None:
        return None
    if isinstance(value, bool):
        return value
    if isinstance(value, str):
        lower = value.strip().lower()
        if lower in ("overlap", "label"):
            return lower
        if lower in ("true", "yes", "1"):
            return True
        if lower in ("false", "no", "0", "none", "off"):
            return False
    raise ValueError(f"{field_name} must be true, false, 'overlap', or 'label', got {value!r}")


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
        hide_raw = entry.get("hide_labels", ())
        hide_labels = tuple(str(item) for item in hide_raw)
        min_frac = _parse_optional_fraction(
            entry.get("min_length_fraction"),
            field_name=f"levels[{idx}].min_length_fraction",
        )
        max_frac = _parse_optional_fraction(
            entry.get("max_length_fraction"),
            field_name=f"levels[{idx}].max_length_fraction",
        )
        if min_frac is not None and max_frac is not None and min_frac > max_frac:
            raise ValueError(
                f"levels[{idx}].min_length_fraction ({min_frac}) must be <= max_length_fraction ({max_frac})"
            )
        show_seq = _parse_show_sequence(
            entry.get("show_sequence"),
            field_name=f"levels[{idx}].show_sequence",
        )
        seq_thresh = entry.get("sequence_threshold_bp")
        raw_trans = entry.get("show_translation")
        if raw_trans is None and "show_protein" in entry:
            raw_trans = entry.get("show_protein")
        show_translation = bool(raw_trans) if raw_trans is not None else None
        dedupe = _parse_dedupe(entry.get("dedupe"), field_name=f"levels[{idx}].dedupe")
        max_chars = entry.get("max_label_chars")
        parsed.append(
            ZoomLevel(
                start=start,
                end=end,
                label=str(entry.get("label", "")),
                only_labels=only_labels,
                drop_labels=drop_labels,
                hide_labels=hide_labels,
                min_length_fraction=min_frac,
                max_length_fraction=max_frac,
                max_label_chars=int(max_chars) if max_chars is not None else None,
                show_coordinates=bool(entry.get("show_coordinates", True)),
                show_sequence=show_seq,
                sequence_threshold_bp=int(seq_thresh) if seq_thresh is not None else None,
                show_translation=show_translation,
                dedupe=dedupe,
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
    hide_raw = raw.get("hide_labels", ())
    hide_labels = tuple(str(item) for item in hide_raw)
    colors = {str(k): str(v) for k, v in dict(raw.get("colors", {})).items()}
    label_colors = {str(k): str(v) for k, v in dict(raw.get("label_colors", {})).items()}
    show_seq_raw = _parse_show_sequence(raw.get("show_sequence"), field_name="show_sequence")
    show_seq = "auto" if show_seq_raw is None else show_seq_raw
    seq_thresh = raw.get("sequence_threshold_bp")
    raw_trans = raw.get("show_translation")
    if raw_trans is None and "show_protein" in raw:
        raw_trans = raw.get("show_protein")
    dedupe_raw = _parse_dedupe(raw.get("dedupe"), field_name="dedupe")
    dedupe = True if dedupe_raw is None else dedupe_raw
    return Config(
        title=str(raw.get("title", "")),
        levels=parse_levels(raw.get("levels")),
        colors=colors,
        label_colors=label_colors,
        only_labels=only_labels,
        drop_labels=drop_labels,
        hide_labels=hide_labels,
        min_length_fraction=_parse_optional_fraction(
            raw.get("min_length_fraction"),
            field_name="min_length_fraction",
        ),
        max_length_fraction=_parse_optional_fraction(
            raw.get("max_length_fraction"),
            field_name="max_length_fraction",
        ),
        width=float(raw.get("width", 16.0)),
        dpi=int(raw.get("dpi", 200)),
        font_size=float(raw.get("font_size", 8.5)),
        max_label_chars=int(raw.get("max_label_chars", 20)),
        show_coords_in_labels=bool(raw.get("show_coords_in_labels", False)),
        show_legend=bool(raw.get("show_legend", True)),
        show_title=bool(raw.get("show_title", True)),
        drop_source=bool(raw.get("drop_source", True)),
        show_sequence=show_seq,
        sequence_threshold_bp=int(seq_thresh) if seq_thresh is not None else None,
        show_translation=bool(raw_trans) if raw_trans is not None else None,
        dedupe=dedupe,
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
