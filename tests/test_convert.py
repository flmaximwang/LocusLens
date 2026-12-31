import json
from pathlib import Path

from Bio import SeqIO

from locuslens import dna_to_genbank, features_from_genbank
from locuslens.cli import main

DEMO_GB = Path(__file__).resolve().parent.parent / "examples" / "pbr322.gb"


def test_dna_to_genbank_raw_sequence_and_features(tmp_path):
    features_json = tmp_path / "features.json"
    features_json.write_text(
        json.dumps(
            [
                {"label": "promoter_A", "type": "promoter", "start": 1, "end": 12, "strand": 1},
                {"label": "gene_X", "type": "CDS", "start": 13, "end": 24, "strand": -1, "product": "protein X"},
            ]
        ),
        encoding="utf-8",
    )
    out_gb = tmp_path / "raw.gb"
    result = dna_to_genbank(
        "ATGCGTACGTAA ATGAAAGGGTTT",
        out_gb,
        circular=False,
        name="test_construct",
        features=features_json,
    )
    assert result == out_gb
    rec = SeqIO.read(str(out_gb), "genbank")
    assert len(rec.seq) == 24
    assert rec.annotations["topology"] == "linear"
    loaded = features_from_genbank(out_gb)
    labels = {f.label for f in loaded if f.feature_type != "source"}
    assert labels == {"promoter_A", "gene_X"}


def test_dna_to_genbank_fasta_and_length(tmp_path):
    fasta = tmp_path / "plasmid.fasta"
    fasta.write_text(">my_vec\nATGCGTACGTACGT\n", encoding="utf-8")
    out_gb = tmp_path / "vec.gb"
    dna_to_genbank(fasta, out_gb, circular=True, length=30)
    rec = SeqIO.read(str(out_gb), "genbank")
    assert len(rec.seq) == 30
    assert str(rec.seq).startswith("ATGCGTACGTACGTNNN")
    assert rec.annotations["topology"] == "circular"
    assert rec.id == "my_vec"


def test_dna_to_genbank_preserves_gb_features(tmp_path):
    out_gb = tmp_path / "copy.gb"
    dna_to_genbank(DEMO_GB, out_gb, circular=True, name="pBR322_copy")
    loaded = features_from_genbank(out_gb)
    assert loaded.length == 4361
    assert any(f.label == "tet" for f in loaded)


def test_cli_from_dna_subcommand(tmp_path):
    out_gb = tmp_path / "cli_oligo.gb"
    out_svg = tmp_path / "cli_oligo.svg"
    features_json = tmp_path / "feats.json"
    features_json.write_text(
        json.dumps([{"label": "ORF1", "type": "CDS", "start": 1, "end": 18, "strand": 1}]),
        encoding="utf-8",
    )
    code = main(
        [
            "from-dna",
            "ATGAAAGGGCCCATTTAA",
            "--out",
            str(out_gb),
            "--linear",
            "--name",
            "oligo1",
            "--features",
            str(features_json),
        ]
    )
    assert code == 0
    assert out_gb.exists()
    render_code = main([str(out_gb), "--out", str(out_svg)])
    assert render_code == 0
    assert out_svg.exists() and "ORF1" in out_svg.read_text(encoding="utf-8")
