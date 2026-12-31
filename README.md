# LocusLens

Publication-quality **linear** DNA feature maps from GenBank (`.gb`) files and a JSON config, with **recursive local zoom**, **per-level visibility filters**, and **automatic sequence/translation display**.

## Features

- **Auto color by feature type**: Distinct palette for `CDS`, `promoter`, `terminator`, `rep_origin`, `signal_peptide`, `misc_feature`, `protein_bind`, `RBS`, and deterministic hash colors for unknown types. Overridable per type (`colors`) and per label (`label_colors`).
- **Feature-type aware styling**: Strand-aware arrows for CDS/signal peptides, bent promoter arrows, T-bar terminators, capsule origins, notched binding-site bars, and minimum-width markers so short adjacent features (e.g. `T7 promoter` 265–283 next to `lac operator` 284–308) are always visible.
- **Collision-free layout**: Labels wrap at spaces and underscores (never mid-word) and stack into as many above/below rows as needed — never silently dropping features. Geometry assertions enforce zero label–label, lane–lane, or label–feature overlaps.
- **Recursive local zoom**: Stack 0..N zoom panels. Each panel highlights the next level's region with a bracket and dashed connectors down to the zoomed panel.
- **Per-level feature visibility**: Filter features independently at each level using `hide_labels`, `only_labels`, `min_length_fraction`, and `max_length_fraction`.
- **Per-level sequence & translation display**: Show aligned color-coded nucleotides (or wrapped monospace rows on medium windows) and CDS amino-acid translation rows via `show_sequence` (`true | false | "auto"`), `sequence_threshold_bp` (auto scales as `plot_width_in * 60 bp/in`), and `show_translation` / `show_protein`.
- **Deterministic vector output**: Stable SVG output (no timestamps, fixed `svg.hashsalt`) plus optional PNG export.

## Installation

Requires Python >= 3.11 and [`uv`](https://docs.astral.sh/uv/).

```bash
uv sync
```

## CLI Usage

```bash
locuslens examples/annotated.gb --config examples/c1b_demo.json --out examples/c1b_demo.svg --png examples/c1b_demo.png
# short alias:
llens examples/annotated.gb --config examples/c1b_demo.json --out examples/c1b_demo.svg --png examples/c1b_demo.png
```

Options:

- `genbank` or `--genbank`: Input GenBank (`.gb` / `.gbk`) file.
- `--config`, `-c`: JSON configuration file (optional; defaults apply if omitted).
- `--out`, `-o`: Output SVG file path (required).
- `--png`: Optional output PNG file path.
- `--dpi`: Override PNG export DPI.
- `--title`: Override figure title.

## JSON Config

All keys are optional and fall back to sensible defaults:

```json
{
  "title": "C1b_N32_L1compact — Recursive Local Zoom",
  "width": 16,
  "font_size": 8.2,
  "max_label_chars": 18,
  "levels": [
    { "start": 1, "end": 7267, "label": "Full plasmid", "min_length_fraction": 0.002, "show_sequence": "auto" },
    { "start": 240, "end": 2560, "label": "Expression cassette", "show_sequence": "auto" },
    { "start": 1530, "end": 1620, "label": "L1_compact linker", "show_sequence": "auto", "show_translation": true }
  ],
  "colors": { "CDS": "#2563eb", "promoter": "#059669" },
  "label_colors": { "T7 promoter": "#047857", "lac operator": "#be185d" },
  "hide_labels": [],
  "only_labels": null,
  "show_sequence": "auto"
}
```

## Python API

```python
from locuslens import (
    features_from_genbank,
    load_config,
    parse_levels,
    plot,
    render,
    save_svg,
)

# One-shot helper
plot("examples/annotated.gb", "examples/c1b_demo.json", "map.svg", png="map.png")

# Lower-level API
features = features_from_genbank("examples/annotated.gb")
config = load_config("examples/c1b_demo.json")
fig = render(features, config)
save_svg(fig, "map.svg")
```

## Demo Example

Rendered from `examples/annotated.gb` (`C1b_N32_L1compact`, pET-26b(+) construct, 7,267 bp) with 3 recursive zoom levels including adjacent `T7 promoter` (265–283) and `lac operator` (284–308):

![C1b_N32_L1compact recursive local zoom](examples/c1b_demo.png)

SVG source: `examples/c1b_demo.svg`

## Development

```bash
uv run pytest
```
