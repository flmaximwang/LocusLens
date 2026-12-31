# LocusLens

Publication-quality **linear** DNA feature maps from GenBank (`.gb`) files and a JSON config, with **recursive local zoom**, **per-level visibility filters**, **feature de-duplication**, **automatic sequence/translation display**, and a built-in **DNA→GenBank converter**.

## Features

- **Auto color by feature type**: Distinct palette for `CDS`, `promoter`, `terminator`, `rep_origin`, `signal_peptide`, `misc_feature`, `protein_bind`, `RBS`, and deterministic hash colors for unknown types. Overridable per type (`colors`) and per label (`label_colors`).
- **Feature-type aware styling**: Strand-aware arrows for CDS/signal peptides, bent promoter arrows, T-bar terminators, capsule origins, notched binding-site bars, and minimum-width markers so short adjacent features are always visible.
- **Built-in de-duplication (`dedupe`)**: Enabled by default (`dedupe: true` / `"overlap"`). Merges duplicate annotations with the same normalized label and overlapping/identical/contained coordinates, keeping the longest/most complete feature (e.g. keeping `CDS` over a bare `gene` stub with the same span). Supports `true`, `false`, `"overlap"`, or `"label"`.
- **Collision-free layout**: Labels wrap at spaces and underscores (never mid-word) and stack into as many above/below rows as needed — never silently dropping features. Geometry assertions enforce zero label–label, lane–lane, or label–feature overlaps.
- **Recursive local zoom**: Stack 0..N zoom panels. Each panel highlights the next level's region with a bracket and dashed connectors down to the zoomed panel.
- **Per-level feature visibility**: Filter features independently at each level using `hide_labels`, `only_labels`, `min_length_fraction`, and `max_length_fraction`.
- **Per-level sequence & translation display**: Show aligned color-coded nucleotides (or wrapped monospace rows on medium windows) and CDS amino-acid translation rows via `show_sequence` (`true | false | "auto"`), `sequence_threshold_bp` (auto scales as `plot_width_in * 60 bp/in`), and `show_translation` / `show_protein`.
- **Built-in DNA→GenBank converter**: Convert FASTA, SnapGene `.dna`, GenBank, plain-text files, or raw DNA sequences (with optional JSON/YAML features) directly into annotated `.gb` files via `locuslens from-dna` or `locuslens.dna_to_genbank()`.
- **Deterministic vector output**: Stable SVG output (no timestamps, fixed `svg.hashsalt`) plus optional PNG export.

## Installation

Requires Python >= 3.11 and [`uv`](https://docs.astral.sh/uv/).

```bash
uv sync
```

## CLI Usage

### Render a feature map

```bash
locuslens examples/pbr322.gb --config examples/pbr322_demo.json --out examples/pbr322_demo.svg --png examples/pbr322_demo.png
# short alias:
llens examples/pbr322.gb --config examples/pbr322_demo.json --out examples/pbr322_demo.svg --png examples/pbr322_demo.png
```

Options:

- `genbank` or `--genbank`: Input GenBank (`.gb` / `.gbk`) file.
- `--config`, `-c`: JSON configuration file (optional; defaults apply if omitted).
- `--out`, `-o`: Output SVG file path (required).
- `--png`: Optional output PNG file path.
- `--dpi`: Override PNG export DPI.
- `--title`: Override figure title.
- `--dedupe`: Override dedupe mode (`true`, `false`, `overlap`, `label`).

### Convert DNA to GenBank

```bash
locuslens from-dna plasmid.fasta --out plasmid.gb --circular --name my_plasmid --features features.json
# or from a SnapGene .dna file or raw DNA string:
locuslens from-dna ATGCGATCGATAA --out oligo.gb --linear --name test_oligo
```

Options:

- `input`: Path to FASTA / SnapGene `.dna` / `.gb` / plain-text file, or raw DNA sequence string.
- `--out`, `-o`: Output GenBank (`.gb`) path (required).
- `--circular` / `--linear`: Output topology (default `--circular`).
- `--name`: Record / locus name.
- `--features`: Optional JSON or YAML file listing features (`label`, `type`, `start`, `end`, `strand`, 1-based inclusive).
- `--length`: Optional target sequence length (pads with `N` or truncates).

## JSON Config

All keys are optional and fall back to sensible defaults:

```json
{
  "title": "pBR322 (NCBI J01749.1) — Recursive Local Zoom",
  "width": 16,
  "font_size": 8.2,
  "max_label_chars": 18,
  "dedupe": true,
  "levels": [
    { "start": 1, "end": 4361, "label": "Full plasmid", "min_length_fraction": 0.004, "show_sequence": "auto" },
    { "start": 1, "end": 1350, "label": "tet resistance region", "min_length_fraction": 0.003, "show_sequence": "auto" },
    { "start": 20, "end": 145, "label": "Promoters P1/P2 & tet start", "show_sequence": "auto", "show_translation": true }
  ],
  "colors": { "CDS": "#2563eb", "promoter": "#059669" },
  "label_colors": { "promoter P1 (6)": "#047857", "tet": "#2563eb" },
  "hide_labels": [],
  "only_labels": null,
  "show_sequence": "auto"
}
```

## Python API

```python
from locuslens import (
    dedupe_features,
    dna_to_genbank,
    features_from_genbank,
    load_config,
    plot,
    render,
    save_svg,
)

# Convert FASTA / SnapGene .dna / raw sequence to GenBank
dna_to_genbank("plasmid.fasta", "plasmid.gb", circular=True, name="my_plasmid", features="features.json")

# One-shot render helper
plot("examples/pbr322.gb", "examples/pbr322_demo.json", "map.svg", png="map.png")

# Lower-level API
features = features_from_genbank("examples/pbr322.gb")
unique_features, dropped = dedupe_features(features, mode=True)
config = load_config("examples/pbr322_demo.json")
fig = render(unique_features, config)
save_svg(fig, "map.svg")
```

## Demo Example

Rendered from the public **pBR322** plasmid (`examples/pbr322.gb`, NCBI GenBank accession `J01749.1`, 4,361 bp, circular) with 3 recursive zoom levels, automatic feature de-duplication, and aligned nucleotide + translation display across the `P1`/`P2` promoters and start of the `tet` CDS:

![pBR322 recursive local zoom](examples/pbr322_demo.png)

SVG source: `examples/pbr322_demo.svg`

## Development

```bash
uv run pytest
```
