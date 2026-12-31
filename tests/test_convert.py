import json
import struct
from pathlib import Path

import pytest
from Bio import SeqIO

from locuslens import UnsupportedFormatError, convert, dna_to_genbank, features_from_genbank
from locuslens.cli import main

DEMO_GB = Path(__file__).resolve().parent.parent / "examples" / "pbr322.gb"


def _make_snapgene_bytes(sequence: str, *, circular: bool = True, feature_xml: str | None = None) -> bytes:
    seq_bytes = sequence.encode("ascii")
    cookie = struct.pack(">BI8sHHH", 0x09, 14, b"SnapGene", 1, 14, 14)
    flags = 0x01 if circular else 0x00
    dna_pkt = struct.pack(">BIB", 0x00, 1 + len(seq_bytes), flags) + seq_bytes
    if feature_xml is None:
        return cookie + dna_pkt
    xml_bytes = feature_xml.encode("utf-8")
    feat_pkt = struct.pack(">BI", 0x0A, len(xml_bytes)) + xml_bytes
    return cookie + dna_pkt + feat_pkt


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


def test_convert_genbank_to_fasta_and_txt(tmp_path):
    out_fa = tmp_path / "pbr322.fa"
    out_fna = tmp_path / "pbr322.fna"
    out_txt = tmp_path / "pbr322.txt"

    assert convert(DEMO_GB, out_fa) == out_fa
    rec = SeqIO.read(str(out_fa), "fasta")
    assert rec.id == "SYNPBR322"
    assert len(rec.seq) == 4361

    assert convert(DEMO_GB, out_fna, name="custom_pbr") == out_fna
    rec_fna = SeqIO.read(str(out_fna), "fasta")
    assert rec_fna.id == "custom_pbr"
    assert len(rec_fna.seq) == 4361

    assert convert(DEMO_GB, out_txt) == out_txt
    txt_seq = out_txt.read_text(encoding="utf-8").strip()
    assert len(txt_seq) == 4361
    assert txt_seq == str(rec.seq)


@pytest.mark.parametrize("in_ext", [".fa", ".fasta", ".fna", ".fas"])
@pytest.mark.parametrize("out_ext", [".gb", ".gbk", ".genbank"])
def test_convert_fasta_variants_to_genbank_variants(tmp_path, in_ext, out_ext):
    in_file = tmp_path / f"sample{in_ext}"
    in_file.write_text(">sample_seq\nATGCGTACGTAA\n", encoding="utf-8")
    out_file = tmp_path / f"out{out_ext}"
    convert(in_file, out_file)
    rec = SeqIO.read(str(out_file), "genbank")
    assert str(rec.seq) == "ATGCGTACGTAA"
    assert rec.annotations["topology"] == "circular"
    assert rec.id == "sample_seq"


def test_convert_txt_and_content_detection(tmp_path):
    plain_txt = tmp_path / "plain.txt"
    plain_txt.write_text("atgc gtac\nttaa\n", encoding="utf-8")
    out_fa = tmp_path / "plain.fasta"
    convert(plain_txt, out_fa)
    rec = SeqIO.read(str(out_fa), "fasta")
    assert rec.id == "plain"
    assert str(rec.seq) == "ATGCGTACTTAA"

    # A .txt file containing FASTA content should be detected by content
    fasta_in_txt = tmp_path / "disguised.txt"
    fasta_in_txt.write_text(">hidden_name\nGGGAAACCC\n", encoding="utf-8")
    out_gb = tmp_path / "from_disguised.gb"
    convert(fasta_in_txt, out_gb)
    gb_rec = SeqIO.read(str(out_gb), "genbank")
    assert gb_rec.id == "hidden_name"
    assert str(gb_rec.seq) == "GGGAAACCC"

    # A .txt file containing GenBank content should preserve features
    gb_in_txt = tmp_path / "pbr_copy.txt"
    gb_in_txt.write_text(DEMO_GB.read_text(encoding="utf-8"), encoding="utf-8")
    out_gb2 = tmp_path / "from_gb_txt.gb"
    convert(gb_in_txt, out_gb2)
    loaded = features_from_genbank(out_gb2)
    assert loaded.length == 4361
    assert any(f.label == "tet" for f in loaded)


def test_convert_snapgene_dna_input(tmp_path):
    feat_xml = (
        "<Features>"
        '<Feature name="GFP" type="CDS" directionality="1">'
        '<Segment range="1-18" color="#00ff00" type="standard"/>'
        "</Feature>"
        "</Features>"
    )
    dna_file = tmp_path / "vector.dna"
    dna_file.write_bytes(_make_snapgene_bytes("ATGAAAGGGCCCATTTAA", circular=True, feature_xml=feat_xml))

    out_gb = tmp_path / "vector.gb"
    convert(dna_file, out_gb)
    loaded = features_from_genbank(out_gb)
    assert loaded.length == 18
    assert loaded.name == "vector"
    assert any(f.label == "GFP" for f in loaded)

    out_fa = tmp_path / "vector.fa"
    convert(dna_file, out_fa)
    rec = SeqIO.read(str(out_fa), "fasta")
    assert rec.id == "vector"
    assert str(rec.seq) == "ATGAAAGGGCCCATTTAA"


def test_convert_raw_dna_string_to_all_outputs(tmp_path):
    out_gb = tmp_path / "oligo.gb"
    out_fa = tmp_path / "oligo.fa"
    out_txt = tmp_path / "oligo.txt"

    convert("ATGAAAGGGCCCATTTAA", out_gb, name="oligo1")
    rec_gb = SeqIO.read(str(out_gb), "genbank")
    assert rec_gb.annotations["topology"] == "circular"
    assert str(rec_gb.seq) == "ATGAAAGGGCCCATTTAA"

    convert("ATGAAAGGGCCCATTTAA", out_fa, name="oligo1")
    rec_fa = SeqIO.read(str(out_fa), "fasta")
    assert rec_fa.id == "oligo1"
    assert str(rec_fa.seq) == "ATGAAAGGGCCCATTTAA"

    convert("ATGAAAGGGCCCATTTAA", out_txt)
    assert out_txt.read_text(encoding="utf-8").strip() == "ATGAAAGGGCCCATTTAA"


def test_convert_unsupported_extensions_raise_clear_errors(tmp_path):
    # Unsupported input extension
    bad_in = tmp_path / "input.xyz"
    bad_in.write_text("ATGCGTAC", encoding="utf-8")
    with pytest.raises(UnsupportedFormatError, match=r"Unsupported input extension.*\.gb.*\.fasta.*\.dna.*\.txt"):
        convert(bad_in, tmp_path / "out.gb")

    # Unsupported output extension
    with pytest.raises(UnsupportedFormatError, match=r"Unsupported output extension.*\.gb.*\.fasta.*\.txt"):
        convert("ATGCGTAC", tmp_path / "out.xyz")

    # Missing output extension
    with pytest.raises(UnsupportedFormatError, match=r"no file extension.*\.gb.*\.fasta.*\.txt"):
        convert("ATGCGTAC", tmp_path / "no_ext_output")

    # SnapGene .dna output (BioPython lacks a SnapGene writer)
    with pytest.raises(UnsupportedFormatError, match=r"SnapGene \(\.dna\) output is not supported.*\.gb.*\.fasta.*\.txt"):
        convert(DEMO_GB, tmp_path / "out.dna")


def test_cli_convert_subcommand_positional(tmp_path):
    out_gb = tmp_path / "cli_oligo.gb"
    out_fa = tmp_path / "cli_oligo.fasta"
    out_txt = tmp_path / "cli_oligo.txt"
    out_svg = tmp_path / "cli_oligo.svg"
    features_json = tmp_path / "feats.json"
    features_json.write_text(
        json.dumps([{"label": "ORF1", "type": "CDS", "start": 1, "end": 18, "strand": 1}]),
        encoding="utf-8",
    )

    code = main(
        [
            "convert",
            "ATGAAAGGGCCCATTTAA",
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
    rec = SeqIO.read(str(out_gb), "genbank")
    assert rec.annotations["topology"] == "linear"

    # GenBank -> FASTA and TXT via positional args
    assert main(["convert", str(out_gb), str(out_fa)]) == 0
    assert str(SeqIO.read(str(out_fa), "fasta").seq) == "ATGAAAGGGCCCATTTAA"

    assert main(["convert", str(out_gb), str(out_txt)]) == 0
    assert out_txt.read_text(encoding="utf-8").strip() == "ATGAAAGGGCCCATTTAA"

    # Render converted GenBank
    render_code = main([str(out_gb), "--out", str(out_svg)])
    assert render_code == 0
    assert out_svg.exists() and "ORF1" in out_svg.read_text(encoding="utf-8")


def test_cli_convert_circular_default(tmp_path):
    out_gb = tmp_path / "default_circ.gb"
    assert main(["convert", "ATGAAAGGGCCCATTTAA", str(out_gb)]) == 0
    rec = SeqIO.read(str(out_gb), "genbank")
    assert rec.annotations["topology"] == "circular"


def test_cli_convert_drops_out_flag_and_errors_on_bad_extensions(tmp_path, capsys):
    # --out / -o must be dropped from `convert`
    with pytest.raises(SystemExit) as exc_out:
        main(["convert", "ATGCGTAC", "--out", str(tmp_path / "x.gb")])
    assert exc_out.value.code != 0

    # Unsupported output extension exits with clear error listing supported extensions
    with pytest.raises(SystemExit) as exc_bad_out:
        main(["convert", str(DEMO_GB), str(tmp_path / "bad.xyz")])
    assert exc_bad_out.value.code != 0
    err = capsys.readouterr().err
    assert ".xyz" in err and ".gb" in err and ".fasta" in err and ".txt" in err

    # SnapGene .dna output exits with clear unsupported error
    with pytest.raises(SystemExit) as exc_dna_out:
        main(["convert", str(DEMO_GB), str(tmp_path / "bad.dna")])
    assert exc_dna_out.value.code != 0
    err_dna = capsys.readouterr().err
    assert ".dna" in err_dna and "not supported" in err_dna

    # Unsupported input extension exits with clear error
    bad_in = tmp_path / "bad.csv"
    bad_in.write_text("ATGC", encoding="utf-8")
    with pytest.raises(SystemExit) as exc_bad_in:
        main(["convert", str(bad_in), str(tmp_path / "out.gb")])
    assert exc_bad_in.value.code != 0
    err_in = capsys.readouterr().err
    assert ".csv" in err_in and ".gb" in err_in and ".dna" in err_in
