from pathlib import Path

from featurezoom.cli import main

DEMO_GB = Path(__file__).resolve().parent.parent / "examples" / "annotated.gb"
DEMO_CFG = Path(__file__).resolve().parent.parent / "examples" / "c1b_demo.json"


def test_cli_positional_and_png(tmp_path):
    svg_out = tmp_path / "cli_map.svg"
    png_out = tmp_path / "cli_map.png"
    code = main([str(DEMO_GB), "--config", str(DEMO_CFG), "--out", str(svg_out), "--png", str(png_out)])
    assert code == 0
    assert svg_out.exists() and svg_out.stat().st_size > 1000
    assert png_out.exists() and png_out.stat().st_size > 1000


def test_cli_genbank_flag(tmp_path):
    svg_out = tmp_path / "cli_flag.svg"
    code = main(["--genbank", str(DEMO_GB), "--out", str(svg_out)])
    assert code == 0
    assert svg_out.exists() and svg_out.stat().st_size > 1000
