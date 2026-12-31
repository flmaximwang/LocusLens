# LocusLens

Publication-quality **linear** DNA and **protein** feature maps from GenBank/GenPept (`.gb`/`.gp`), FASTA (`.faa`/`.pep`/`.prot`/`.fa`/`.fasta`), SnapGene (`.dna`), or plain-text files with a JSON config — featuring **recursive local zoom**, **per-level visibility filters**, **feature de-duplication**, **automatic nucleotide/amino-acid sequence display**, and a built-in **DNA & protein format converter**.

## Features

- **DNA & protein support**: Auto-detects DNA vs. protein from extension, GenBank `mol_type`, and sequence content (with explicit `--molecule-type auto|dna|protein` override). Renders `bp` coordinates + nucleotide/CDS-translation tracks for DNA, and `aa` coordinates + color-coded single-letter amino-acid tracks for proteins.
- **Multi-record aware**: Preserves all records on conversion (e.g. multi-record `.faa` ↔ `.gb`), supports selecting a record (`--record <name|index>`) or rendering every record (`--all --out-dir <dir>`), and never silently drops records when given a single `--out` file.
- **Auto color by feature type**: Distinct palette for DNA (`CDS`, `promoter`, `terminator`, `rep_origin`, `signal_peptide`, `misc_feature`, `protein_bind`, `RBS`) and protein (`Domain`, `Region`, `Site`, `Active_site`, `Binding`, `Helix`, `Strand`, `Signal`, `Motif`, `Transmembrane`, `Mod_res`, etc.), plus deterministic hash colors for unknown types. Overridable per type (`colors`) and per label (`label_colors`).
- **Feature-type aware styling**: Strand-aware arrows for CDS/signal peptides, bent promoter arrows, T-bar terminators, capsule origins, notched binding/active-site markers, and minimum-width markers so short adjacent features are always visible.
- **Built-in de-duplication (`dedupe`)**: Enabled by default (`dedupe: true` / `"overlap"`). Merges duplicate annotations with the same normalized label and overlapping/identical/contained coordinates, keeping the longest/most complete feature (e.g. keeping `CDS` over a bare `gene` stub with the same span). Supports `true`, `false`, `"overlap"`, or `"label"`.
- **Collision-free layout**: Labels wrap at spaces and underscores (never mid-word) and stack into as many above/below rows as needed — never silently dropping features. Geometry assertions enforce zero label–label, lane–lane, or label–feature overlaps.
- **Recursive local zoom**: Stack 0..N zoom panels. Each panel highlights the next level's region with a bracket and dashed connectors down to the zoomed panel.
- **Per-level feature visibility**: Filter features independently at each level using `hide_labels`, `only_labels`, `min_length_fraction`, and `max_length_fraction`.
- **Per-level sequence & translation display**: Show aligned color-coded nucleotides or amino acids (or wrapped monospace rows on medium windows) via `show_sequence` (`true | false | "auto"`), `sequence_threshold_bp` / `sequence_threshold_aa`, and `show_translation` / `show_protein` (for DNA CDS tracks; protein records never duplicate translation rows).
- **Built-in DNA & protein format converter**: Convert between GenBank/GenPept (`.gb`/`.gbk`/`.genbank`/`.gp`/`.gpff`), FASTA (`.fa`/`.fasta`/`.fna`/`.fas`/`.faa`/`.pep`/`.prot`), SnapGene `.dna` (input), plain `.txt`, and raw sequence strings via `locuslens convert <in> <out>` or `locuslens.convert()`.
- **Deterministic vector output**: Stable SVG output (no timestamps, fixed `svg.hashsalt`) plus optional PNG export.

## Installation

Requires Python >= 3.11.

```bash
# Install from PyPI:
pip install locuslens

# Or install as an isolated CLI tool:
uv tool install locuslens

# Install from a local checkout:
uv sync
uv tool install .
```

## CLI Usage

### Render a DNA or protein feature map

```bash
# DNA GenBank example:
locuslens examples/pbr322.gb --config examples/pbr322_demo.json --out examples/pbr322_demo.svg --png examples/pbr322_demo.png

# Protein GenBank (GenPept) example:
locuslens examples/gfp_p42212.gb --config examples/gfp_demo.json --out examples/gfp_demo.svg --png examples/gfp_demo.png

# Multi-record protein FASTA — select one record by ID or 1-based index:
locuslens examples/public_proteins.faa --record GFP_AEQVI --features domains.json --out gfp.svg
locuslens examples/public_proteins.faa --record 2 --out ubiquitin.svg

# Multi-record protein FASTA — render all records into a directory:
locuslens examples/public_proteins.faa --all --out-dir out_maps/ --png out_maps/

# short alias:
llens examples/gfp_p42212.gb --config examples/gfp_demo.json --out gfp.svg
```

Options:

- `input` or `--genbank`: Input sequence file (`.gb`/`.gbk`/`.genbank`/`.gp`/`.gpff`, `.faa`/`.pep`/`.prot`/`.fa`/`.fasta`/`.fna`/`.fas`, `.dna`, `.txt`).
- `--config`, `-c`: JSON configuration file (optional; defaults apply if omitted). May also supply `features` (list or `{record_id: [...]}` map) and `features_by_record`.
- `--features`: Optional external JSON/YAML feature annotations file (list or `{record_id: [...]}` map).
- `--out`, `-o`: Output SVG file path (single-record mode). Multi-record inputs reject a single `--out` unless `--record` is specified.
- `--all` / `--out-dir`: Render every record in a multi-record file to `<dir>/<record_id>.svg`.
- `--record`, `-r`: Select a single record from a multi-record input by ID/name or 1-based index.
- `--molecule-type`: Force sequence mode: `auto` (default), `dna`, or `protein`.
- `--png`: Optional output PNG file path (single-record) or PNG directory (with `--all`/`--out-dir`).
- `--dpi`: Override PNG export DPI.
- `--title`: Override figure title.
- `--dedupe`: Override dedupe mode (`true`, `false`, `overlap`, `label`).

### Convert between DNA & protein formats

```bash
# DNA conversions:
locuslens convert plasmid.fasta plasmid.gb --circular --name my_plasmid --features features.json
locuslens convert examples/pbr322.gb pbr322.fasta
locuslens convert examples/pbr322.gb pbr322.txt
locuslens convert ATGCGATCGATAA oligo.gb --linear --name test_oligo

# Protein conversions (preserves all records in multi-record files):
locuslens convert examples/public_proteins.faa proteins.gb
locuslens convert examples/gfp_p42212.gb gfp.faa
locuslens convert MSKGEELFTGVVPIL gfp_frag.gb --name gfp_frag

# Explicit override for short/ambiguous sequences:
locuslens convert ACGTACGT short_peptide.faa --molecule-type protein
```

Format & molecule-type detection:

- **Supported inputs**: `.gb`, `.gbk`, `.genbank`, `.gp`, `.gpff` (GenBank/GenPept), `.fa`, `.fasta`, `.fna`, `.fas` (DNA or protein FASTA), `.faa`, `.pep`, `.prot` (protein FASTA), `.dna` (SnapGene DNA), `.txt` (plain sequence), or a raw sequence string.
- **Supported outputs**: `.gb`, `.gbk`, `.genbank`, `.gp`, `.gpff` (GenBank/GenPept — writes `mol_type=protein` for protein records), `.fa`, `.fasta`, `.fna` (DNA), `.faa`, `.pep`, `.prot` (protein), `.txt` (single-record plain sequence). Unsupported extensions (including `.dna` output, which BioPython cannot write) and mismatched DNA/protein extensions exit with a clear error.
- **Deterministic auto-detection**: Explicit `--molecule-type` wins, then GenBank `mol_type` / `aa` metadata, then single-type extensions (`.faa`/`.pep`/`.prot`/`.gp`/`.gpff` → protein; `.fna`/`.dna` → DNA), then content (protein only when at least one unambiguous amino acid outside DNA IUPAC — `E, F, I, L, P, Q, J, O, U, X, Z, *` — is present). Short DNA-looking strings are never inferred as protein without an explicit extension or `--molecule-type protein`.

Options:

- `input`: Positional input sequence path or raw DNA/protein string.
- `output`: Positional output file path (format detected from extension).
- `--circular` / `--linear`: GenBank output topology for DNA (default `--circular`; protein GenBank records are always linear with `mol_type="protein"`).
- `--molecule-type`: Sequence type override (`auto`, `dna`, `protein`).
- `--name`: Record / locus name (single-record inputs).
- `--features`: Optional JSON or YAML file listing features (flat list for single-record or `{record_id: [...]}` map for multi-record GenBank output).
- `--length`: Optional target sequence length (pads with `N` for DNA or `X` for protein, or truncates).

## JSON Config

All keys are optional and fall back to sensible defaults:

```json
{
  "title": "Aequorea victoria GFP (UniProt P42212) — Recursive Protein Zoom",
  "width": 16,
  "font_size": 8.2,
  "max_label_chars": 18,
  "dedupe": true,
  "levels": [
    { "start": 1, "end": 238, "label": "Full GFP", "show_sequence": false },
    { "start": 40, "end": 118, "label": "Central alpha-helix & catalytic R96", "show_sequence": "auto" },
    { "start": 54, "end": 82, "label": "Chromophore SYG (65-67)", "show_sequence": true }
  ],
  "features": [
    { "label": "Chromophore (SYG)", "type": "Site", "start": 65, "end": 67 }
  ],
  "colors": { "Domain": "#0284c7", "Helix": "#059669", "Site": "#dc2626" },
  "label_colors": { "Chromophore (SYG)": "#b91c1c" },
  "show_sequence": "auto"
}
```

## Python API

```python
from locuslens import (
    convert,
    dedupe_features,
    dna_to_genbank,
    features_from_file,
    features_from_genbank,
    load_config,
    load_records,
    plot,
    plot_all,
    render,
    save_svg,
)

# Generic DNA & protein converter (auto-detects format and molecule type)
convert("examples/public_proteins.faa", "proteins.gb")
convert("examples/pbr322.gb", "pbr322.fasta")

# Direct DNA -> GenBank helper (preserved for compatibility)
dna_to_genbank("plasmid.fasta", "plasmid.gb", circular=True, name="my_plasmid", features="features.json")

# One-shot render helpers (DNA or protein, single or multi-record)
plot("examples/gfp_p42212.gb", "examples/gfp_demo.json", "gfp.svg", png="gfp.png")
plot("examples/public_proteins.faa", None, "ubiq.svg", record="UBIQ_HUMAN")
plot_all("examples/public_proteins.faa", None, "out_maps/", png_dir="out_maps/")

# Lower-level API
features = features_from_file("examples/gfp_p42212.gb")
unique_features, dropped = dedupe_features(features, mode=True)
config = load_config("examples/gfp_demo.json")
fig = render(unique_features, config)
save_svg(fig, "gfp.svg")
```

## Demo Examples

### DNA: pBR322 Plasmid (`examples/pbr322.gb`)

Rendered from the public **pBR322** plasmid (`examples/pbr322.gb`, NCBI GenBank accession `J01749.1`, 4,361 bp, circular) with 3 recursive zoom levels, automatic feature de-duplication, and aligned nucleotide + translation display across the `P1`/`P2` promoters and start of the `tet` CDS:

![pBR322 recursive local zoom](https://raw.githubusercontent.com/flmaximwang/LocusLens/main/examples/pbr322_demo.png)

SVG source: [examples/pbr322_demo.svg](https://github.com/flmaximwang/LocusLens/blob/main/examples/pbr322_demo.svg)

### Protein: *Aequorea victoria* GFP (`examples/gfp_p42212.gb`, `examples/public_proteins.faa`)

Rendered from the public **GFP** protein sequence (`examples/gfp_p42212.gb`, UniProt `P42212`, 238 aa) with 3 recursive zoom levels and single-letter color-coded amino-acid sequence display zooming into the `SYG` chromophore (aa 65–67):

![GFP recursive protein zoom](https://raw.githubusercontent.com/flmaximwang/LocusLens/main/examples/gfp_demo.png)

SVG source: [examples/gfp_demo.svg](https://github.com/flmaximwang/LocusLens/blob/main/examples/gfp_demo.svg)

## Development

```bash
uv run pytest
```

## Releasing

Releases are published automatically from version tags:

1. Update `version` in `pyproject.toml` and commit the change.
2. Push a matching tag, for example `git tag v0.4.0 && git push origin v0.4.0`.
3. GitHub Actions builds and verifies the distributions, publishes them to PyPI via Trusted Publishing, and creates a GitHub Release with the wheel and source archive attached.

The release workflow expects a PyPI Trusted Publisher configured with:

- Owner: `flmaximwang`
- Repository: `LocusLens`
- Workflow: `release.yml`
- Environment: `pypi`

## License

This project is licensed under the [MIT License](LICENSE).
