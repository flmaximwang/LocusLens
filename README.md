# LocusLens

Publication-quality **linear** DNA feature maps from GenBank (`.gb`) files and a JSON config, with **recursive local zoom**, **per-level visibility filters**, **feature de-duplication**, **automatic sequence/translation display**, and a built-in **DNA format converter**.

## Features

- **Auto color by feature type**: Distinct palette for `CDS`, `promoter`, `terminator`, `rep_origin`, `signal_peptide`, `misc_feature`, `protein_bind`, `RBS`, and deterministic hash colors for unknown types. Overridable per type (`colors`) and per label (`label_colors`).
- **Feature-type aware styling**: Strand-aware arrows for CDS/signal peptides, bent promoter arrows, T-bar terminators, capsule origins, notched binding-site bars, and minimum-width markers so short adjacent features are always visible.
- **Built-in de-duplication (`dedupe`)**: Enabled by default (`dedupe: true` / `"overlap"`). Merges duplicate annotations with the same normalized label and overlapping/identical/contained coordinates, keeping the longest/most complete feature (e.g. keeping `CDS` over a bare `gene` stub with the same span). Supports `true`, `false`, `"overlap"`, or `"label"`.
- **Collision-free layout**: Labels wrap at spaces and underscores (never mid-word) and stack into as many above/below rows as needed — never silently dropping features. Geometry assertions enforce zero label–label, lane–lane, or label–feature overlaps.
- **Recursive local zoom**: Stack 0..N zoom panels. Each panel highlights the next level's region with a bracket and dashed connectors down to the zoomed panel.
- **Per-level feature visibility**: Filter features independently at each level using `hide_labels`, `only_labels`, `min_length_fraction`, and `max_length_fraction`.
- **Per-level sequence & translation display**: Show aligned color-coded nucleotides (or wrapped monospace rows on medium windows) and CDS amino-acid translation rows via `show_sequence` (`true | false | "auto"`), `sequence_threshold_bp` (auto scales as `plot_width_in * 60 bp/in`), and `show_translation` / `show_protein`.
- **Built-in DNA format converter**: Convert between GenBank (`.gb`/`.gbk`/`.genbank`), FASTA (`.fa`/`.fasta`/`.fna`/`.fas` input, `.fa`/`.fasta`/`.fna` output), SnapGene `.dna` (input), plain DNA `.txt`, and raw DNA sequences (with optional JSON/YAML features for GenBank output) via `locuslens convert <in> <out>` or `locuslens.convert()`.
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

### Convert between DNA formats

```bash
locuslens convert plasmid.fasta plasmid.gb --circular --name my_plasmid --features features.json
# GenBank to FASTA or plain sequence:
locuslens convert examples/pbr322.gb pbr322.fasta
locuslens convert examples/pbr322.gb pbr322.txt
# SnapGene .dna or raw DNA string to GenBank:
locuslens convert plasmid.dna plasmid.gb
locuslens convert ATGCGATCGATAA oligo.gb --linear --name test_oligo
```

Format auto-detection:

- **Supported inputs**: `.gb`, `.gbk`, `.genbank` (GenBank), `.fa`, `.fasta`, `.fna`, `.fas` (FASTA), `.dna` (SnapGene), `.txt` (plain DNA), or a raw DNA sequence string. Input format is detected from both extension and file content.
- **Supported outputs**: `.gb`, `.gbk`, `.genbank` (GenBank, with features when present/provided), `.fa`, `.fasta`, `.fna` (FASTA), `.txt` (plain DNA sequence). Unsupported extensions (including `.dna`, which BioPython can read but cannot write) exit with a clear error listing supported formats.

Options:

- `input`: Positional input sequence path or raw DNA sequence string.
- `output`: Positional output file path (format detected from extension).
- `--circular` / `--linear`: GenBank output topology (default `--circular`).
- `--name`: Record / locus name.
- `--features`: Optional JSON or YAML file listing features (`label`, `type`, `start`, `end`, `strand`, 1-based inclusive) for GenBank output.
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
    convert,
    dedupe_features,
    dna_to_genbank,
    features_from_genbank,
    load_config,
    plot,
    render,
    save_svg,
)

# Generic format converter (auto-detects input & output formats)
convert("plasmid.fasta", "plasmid.gb", circular=True, name="my_plasmid", features="features.json")
convert("examples/pbr322.gb", "pbr322.fasta")
convert("examples/pbr322.gb", "pbr322.txt")

# Direct DNA -> GenBank helper (preserved for compatibility)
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
