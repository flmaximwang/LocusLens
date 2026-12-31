import json
from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from locuslens import (
    Config,
    Feature,
    FeatureCollection,
    MultiRecordError,
    UnsupportedFormatError,
    ZoomLevel,
    assert_no_overlaps,
    convert,
    detect_molecule_type,
    features_from_file,
    features_from_genbank,
    layout_panel,
    load_records,
    plot,
    plot_all,
    render,
    save_svg,
)
from locuslens.cli import main

EXAMPLES_DIR = Path(__file__).resolve().parent.parent / "examples"
DEMO_PROT_FAA = EXAMPLES_DIR / "public_proteins.faa"
DEMO_GFP_GB = EXAMPLES_DIR / "gfp_p42212.gb"
DEMO_GFP_CFG = EXAMPLES_DIR / "gfp_demo.json"


def test_molecule_type_detection_rules_and_overrides():
    # Short DNA-looking strings are NEVER inferred as protein without explicit extension/override
    assert detect_molecule_type("ATGCGATCGATAA") == "dna"
    assert detect_molecule_type("ACGT") == "dna"
    assert detect_molecule_type("ATGCRYSWKMBDHVN") == "dna"

    # Unambiguous protein residues (E, F, I, L, P, Q, etc.) detect as protein
    assert detect_molecule_type("MSKGEELFTGVVPIL") == "protein"
    assert detect_molecule_type("MQIFVKTLTGK") == "protein"

    # Explicit protein extensions force protein even for DNA-looking sequences
    for ext in (".faa", ".pep", ".prot", ".gp", ".gpff"):
        assert detect_molecule_type("ACGTACGT", extension=ext) == "protein"

    # Explicit override works and validates alphabet
    assert detect_molecule_type("ACGTACGT", override="protein") == "protein"
    with pytest.raises(ValueError, match="non-DNA"):
        detect_molecule_type("MSKGEELFT", override="dna")

    # Protein sequence in DNA-only .fna raises a clear error
    with pytest.raises(ValueError, match=r"DNA-only extension '\.fna'"):
        detect_molecule_type("MSKGEELFT", extension=".fna")


@pytest.mark.parametrize("in_ext", [".faa", ".pep", ".prot", ".fa", ".fasta"])
def test_convert_multi_record_protein_fasta_to_genbank_and_fasta(tmp_path, in_ext):
    src = tmp_path / f"proteins{in_ext}"
    src.write_text(DEMO_PROT_FAA.read_text(encoding="utf-8"), encoding="utf-8")

    # Convert to protein GenBank (.gb) -> preserves ALL records with mol_type=protein
    out_gb = tmp_path / "proteins.gb"
    convert(src, out_gb)
    gb_records = list(SeqIO.parse(str(out_gb), "genbank"))
    assert len(gb_records) == 2
    assert [r.id for r in gb_records] == ["GFP_AEQVI", "UBIQ_HUMAN"]
    assert [len(r.seq) for r in gb_records] == [238, 76]
    for rec in gb_records:
        assert rec.annotations["molecule_type"] == "protein"
        sources = [f for f in rec.features if f.type == "source"]
        assert sources and sources[0].qualifiers.get("mol_type") == ["protein"]

    # Round-trip multi-record protein GenBank -> .faa preserves ALL records
    out_faa = tmp_path / "roundtrip.faa"
    convert(out_gb, out_faa)
    faa_records = list(SeqIO.parse(str(out_faa), "fasta"))
    assert len(faa_records) == 2
    assert [r.id for r in faa_records] == ["GFP_AEQVI", "UBIQ_HUMAN"]
    assert str(faa_records[0].seq) == str(gb_records[0].seq)
    assert str(faa_records[1].seq) == str(gb_records[1].seq)


def test_convert_multi_record_features_map_and_prot_length_padding(tmp_path):
    feat_map = {
        "GFP_AEQVI": [{"label": "Chromophore (SYG)", "type": "Site", "start": 65, "end": 67}],
        "UBIQ_HUMAN": [{"label": "Lys48", "type": "Site", "start": 48, "end": 48}],
    }
    out_gb = tmp_path / "annotated.gb"
    convert(DEMO_PROT_FAA, out_gb, features=feat_map)
    loaded = load_records(out_gb)
    assert len(loaded) == 2
    assert loaded[0].is_protein and loaded[1].is_protein
    assert any(f.label == "Chromophore (SYG)" for f in loaded[0])
    assert any(f.label == "Lys48" for f in loaded[1])

    # Flat feature list on multi-record input fails clearly
    with pytest.raises(ValueError, match="multi-record"):
        convert(DEMO_PROT_FAA, tmp_path / "bad.gb", features=[{"label": "X", "start": 1, "end": 5}])

    # Multi-record -> .txt fails clearly instead of dropping/merging records
    with pytest.raises(ValueError, match="Cannot write 2 records to plain text"):
        convert(DEMO_PROT_FAA, tmp_path / "bad.txt")

    # Protein --length pads with X (not N)
    out_padded = tmp_path / "padded.gb"
    convert("MSKGEELFT", out_padded, name="short_gfp", length=15)
    rec = SeqIO.read(str(out_padded), "genbank")
    assert rec.annotations["molecule_type"] == "protein"
    assert str(rec.seq) == "MSKGEELFTXXXXXX"


def test_convert_mismatched_dna_protein_extensions_and_override(tmp_path):
    # DNA string -> protein-only .faa fails cleanly unless --molecule-type protein
    with pytest.raises(UnsupportedFormatError, match="for protein sequences"):
        convert("ATGCGATCGATAA", tmp_path / "bad.faa")

    # Explicit protein override allows DNA-looking short peptide -> .faa
    ok_faa = tmp_path / "short_pep.faa"
    convert("ACGTACGT", ok_faa, name="pep1", molecule_type="protein")
    rec = SeqIO.read(str(ok_faa), "fasta")
    assert rec.id == "pep1" and str(rec.seq) == "ACGTACGT"

    # Protein input -> DNA-only .fna fails cleanly
    with pytest.raises(UnsupportedFormatError, match="for DNA sequences"):
        convert(DEMO_GFP_GB, tmp_path / "bad.fna")

    # Protein input -> SnapGene .dna fails cleanly
    with pytest.raises(UnsupportedFormatError, match="SnapGene"):
        convert(DEMO_GFP_GB, tmp_path / "bad.dna")


def test_protein_render_zoom_sequence_and_no_duplicate_cds_translation(tmp_path):
    # Render public GFP protein GenBank with recursive zoom config
    svg_out = tmp_path / "gfp.svg"
    png_out = tmp_path / "gfp.png"
    plot(DEMO_GFP_GB, DEMO_GFP_CFG, svg_out, png=png_out)
    assert svg_out.exists() and png_out.exists()
    svg_text = svg_out.read_text(encoding="utf-8")
    assert "aa window)" in svg_text
    assert "54–82 aa" in svg_text
    assert "bp window)" not in svg_text
    assert "Chromophore (SYG)" in svg_text

    # Verify layout details directly in aligned & wrapped modes
    gfp = features_from_genbank(DEMO_GFP_GB)
    assert gfp.molecule_type == "protein"
    assert gfp.unit_label == "aa"
    cfg = Config(width=16.0, show_sequence="auto", show_translation=True)

    aligned = layout_panel(gfp, cfg, ZoomLevel(54, 82, label="chromo"), index=0, plot_width=14.9)
    assert aligned.is_protein
    assert aligned.sequence_shown
    assert aligned.sequence_mode == "aligned"
    assert aligned.translation_tracks == []
    assert_no_overlaps(aligned)

    wrapped = layout_panel(gfp, cfg, ZoomLevel(1, 238, label="full", show_sequence=True), index=1, plot_width=14.9)
    assert wrapped.is_protein
    assert wrapped.sequence_shown
    assert wrapped.sequence_mode == "wrapped"
    assert wrapped.translation_tracks == []
    assert_no_overlaps(wrapped)

    # Protein GenPept record carrying a CDS feature with /translation must NOT duplicate translation tracks
    genpept_with_cds = tmp_path / "genpept_cds.gb"
    seq_str = "MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTT"
    rec = SeqRecord(
        Seq(seq_str),
        id="TEST_PROT",
        name="TEST_PROT",
        annotations={"molecule_type": "protein", "topology": "linear"},
        features=[
            SeqFeature(FeatureLocation(0, len(seq_str)), type="source", qualifiers={"mol_type": ["protein"]}),
            SeqFeature(
                FeatureLocation(0, len(seq_str)),
                type="CDS",
                qualifiers={"gene": ["gfp"], "translation": [seq_str]},
            ),
            SeqFeature(FeatureLocation(4, 14), type="Region", qualifiers={"region_name": ["N-region"]}),
        ],
    )
    SeqIO.write(rec, str(genpept_with_cds), "genbank")
    loaded_cds = features_from_genbank(genpept_with_cds)
    assert loaded_cds.is_protein
    assert any(f.label == "N-region" for f in loaded_cds)
    ly_cds = layout_panel(
        loaded_cds,
        Config(width=16.0, show_sequence=True, show_translation=True),
        ZoomLevel(1, len(seq_str), label="cds_prot"),
        index=0,
        plot_width=14.9,
    )
    assert ly_cds.sequence_shown
    assert ly_cds.translation_tracks == []
    assert_no_overlaps(ly_cds)


def test_protein_fasta_with_config_and_manifest_features_no_duplication(tmp_path):
    cfg_path = tmp_path / "prot_cfg.json"
    cfg_path.write_text(
        json.dumps(
            {
                "title": "Ubiquitin from FASTA",
                "dedupe": False,
                "show_sequence": True,
                "features_by_record": {
                    "UBIQ_HUMAN": [
                        {"label": "Lys48", "type": "Site", "start": 48, "end": 48},
                        {"label": "Lys63", "type": "Site", "start": 63, "end": 63},
                        {"label": "C-term GG", "type": "Motif", "start": 75, "end": 76},
                    ]
                },
            }
        ),
        encoding="utf-8",
    )
    svg_out = tmp_path / "ubiq.svg"
    code = main(
        [
            str(DEMO_PROT_FAA),
            "--record",
            "UBIQ_HUMAN",
            "--config",
            str(cfg_path),
            "--out",
            str(svg_out),
        ]
    )
    assert code == 0
    svg_text = svg_out.read_text(encoding="utf-8")
    assert "aa window)" in svg_text
    assert svg_text.count("Lys48") == 1
    assert svg_text.count("Lys63") == 1
    assert svg_text.count("C-term GG") == 1


def test_multi_record_selection_all_mode_and_safety_errors(tmp_path, capsys):
    # Python API: features_from_file rejects multi-record without selector
    with pytest.raises(MultiRecordError) as exc_mr:
        features_from_file(DEMO_PROT_FAA)
    assert len(exc_mr.value.records) == 2
    assert "GFP_AEQVI" in str(exc_mr.value) and "UBIQ_HUMAN" in str(exc_mr.value)

    # CLI: single --out on multi-record file MUST reject and list available records
    with pytest.raises(SystemExit) as exc_single:
        main([str(DEMO_PROT_FAA), "--out", str(tmp_path / "single.svg")])
    assert exc_single.value.code != 0
    err = capsys.readouterr().err
    assert "GFP_AEQVI" in err and "UBIQ_HUMAN" in err and "--record" in err and "--all" in err

    # CLI: --record by 1-based index works
    out_idx = tmp_path / "rec2.svg"
    assert main([str(DEMO_PROT_FAA), "--record", "2", "--out", str(out_idx)]) == 0
    assert "UBIQ_HUMAN" in out_idx.read_text(encoding="utf-8")

    # CLI: invalid --record fails clearly listing available records
    with pytest.raises(SystemExit) as exc_bad_rec:
        main([str(DEMO_PROT_FAA), "--record", "NO_SUCH_PROT", "--out", str(tmp_path / "x.svg")])
    assert exc_bad_rec.value.code != 0
    assert "GFP_AEQVI" in capsys.readouterr().err

    # CLI: --all with single .svg file rejects cleanly
    with pytest.raises(SystemExit) as exc_all_svg:
        main([str(DEMO_PROT_FAA), "--all", "--out", str(tmp_path / "bad.svg")])
    assert exc_all_svg.value.code != 0

    # CLI: --all --out-dir renders all records to SVG and PNG
    out_dir = tmp_path / "all_maps"
    assert main([str(DEMO_PROT_FAA), "--all", "--out-dir", str(out_dir), "--png", str(out_dir)]) == 0
    assert (out_dir / "GFP_AEQVI.svg").exists()
    assert (out_dir / "GFP_AEQVI.png").exists()
    assert (out_dir / "UBIQ_HUMAN.svg").exists()
    assert (out_dir / "UBIQ_HUMAN.png").exists()

    # Python API: plot_all renders every record
    api_dir = tmp_path / "api_all"
    written = plot_all(DEMO_PROT_FAA, None, api_dir)
    assert [p.name for p in written] == ["GFP_AEQVI.svg", "UBIQ_HUMAN.svg"]


def test_cli_convert_protein_and_override(tmp_path):
    out_gb = tmp_path / "cli_prots.gb"
    assert main(["convert", str(DEMO_PROT_FAA), str(out_gb)]) == 0
    recs = list(SeqIO.parse(str(out_gb), "genbank"))
    assert len(recs) == 2
    assert all(r.annotations["molecule_type"] == "protein" for r in recs)

    out_pep = tmp_path / "short.pep"
    assert main(["convert", "ACGTACGT", str(out_pep), "--molecule-type", "protein", "--name", "short_p"]) == 0
    rec = SeqIO.read(str(out_pep), "fasta")
    assert rec.id == "short_p" and str(rec.seq) == "ACGTACGT"


def test_protein_dedupe_filters_and_cli_features_flag(tmp_path):
    # Protein mode dedupe + per-level hide_labels/min_length_fraction
    gfp = features_from_genbank(DEMO_GFP_GB)
    dup_feat = Feature(start=65, end=67, feature_type="Region", label="Chromophore (SYG)")
    enriched = FeatureCollection(
        [*gfp, dup_feat],
        length=gfp.length,
        name=gfp.name,
        sequence=gfp.sequence,
        molecule_type="protein",
    )
    cfg = Config(width=16.0, dedupe=True)
    lvl = ZoomLevel(start=1, end=238, label="filtered", hide_labels=("N-terminal cap",), min_length_fraction=0.01)
    ly = layout_panel(enriched, cfg, lvl, index=0, plot_width=14.9)
    assert ly.deduped_count >= 1
    labels = {pf.feature.label for pf in ly.features}
    assert "N-terminal cap" not in labels
    assert "Arg96" not in labels  # 1/238 < 0.01
    assert "Chromophore (SYG)" in labels
    assert_no_overlaps(ly)

    # CLI --features flag on protein FASTA render
    feats_file = tmp_path / "ubq_feats.json"
    feats_file.write_text(
        json.dumps([{"label": "Lys48_site", "type": "Site", "start": 48, "end": 48}]),
        encoding="utf-8",
    )
    out_svg = tmp_path / "ubq_cli_feats.svg"
    assert (
        main(
            [
                str(DEMO_PROT_FAA),
                "--record",
                "UBIQ_HUMAN",
                "--features",
                str(feats_file),
                "--out",
                str(out_svg),
            ]
        )
        == 0
    )
    assert "Lys48_site" in out_svg.read_text(encoding="utf-8")

