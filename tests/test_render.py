from pathlib import Path

from locuslens import Config, ZoomLevel, features_from_genbank, plot, render, save_svg

DEMO_GB = Path(__file__).resolve().parent.parent / "examples" / "pbr322.gb"
DEMO_CFG = Path(__file__).resolve().parent.parent / "examples" / "pbr322_demo.json"


def test_recursive_zoom_two_and_three_levels():
    features = features_from_genbank(DEMO_GB)

    cfg_2 = Config(
        title="Two levels",
        levels=(
            ZoomLevel(start=1, end=1350, label="tet region"),
            ZoomLevel(start=20, end=145, label="promoters"),
        ),
    )
    fig_2 = render(features, cfg_2)
    assert len(fig_2.axes) == 2

    cfg_3 = Config(
        title="Three levels",
        levels=(
            ZoomLevel(start=1, end=4361, label="plasmid"),
            ZoomLevel(start=1, end=1350, label="tet region"),
            ZoomLevel(start=20, end=145, label="promoters"),
        ),
    )
    fig_3 = render(features, cfg_3)
    assert len(fig_3.axes) == 3


def test_default_single_overview_level():
    features = features_from_genbank(DEMO_GB)
    fig = render(features, Config(title="Overview"))
    assert len(fig.axes) == 1


def test_deterministic_svg_output(tmp_path):
    features = features_from_genbank(DEMO_GB)
    cfg = Config(
        title="Determinism test",
        levels=(
            ZoomLevel(start=1, end=1350, label="tet region"),
            ZoomLevel(start=20, end=145, label="promoters"),
        ),
    )
    svg_1 = tmp_path / "run1.svg"
    svg_2 = tmp_path / "run2.svg"
    save_svg(render(features, cfg), svg_1)
    save_svg(render(features, cfg), svg_2)

    bytes_1 = svg_1.read_bytes()
    bytes_2 = svg_2.read_bytes()
    assert bytes_1 == bytes_2
    text = bytes_1.decode("utf-8")
    assert "<dc:date>" not in text
    assert "promoter P1 (6)" in text
    assert "promoter P2 (6)" in text


def test_plot_helper_writes_svg_and_png(tmp_path):
    svg_out = tmp_path / "map.svg"
    png_out = tmp_path / "map.png"
    result = plot(DEMO_GB, DEMO_CFG, svg_out, png=png_out)
    assert result == svg_out
    assert svg_out.exists() and svg_out.stat().st_size > 1000
    assert png_out.exists() and png_out.stat().st_size > 1000
