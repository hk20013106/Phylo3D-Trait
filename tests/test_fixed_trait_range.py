"""A common raw domain preserves cross-tree comparability."""
import pytest

from phylo3d_trait.renderer import build_figure, build_plot_data
from phylo3d_trait.four_layer_renderer import _build_payload
from phylo3d_trait.tree import compute_stable_node_id, parse_tree
from phylo3d_trait.cli import build_parser


def data(b=9, **kwargs):
    return build_plot_data(parse_tree("(A:10,B:10);"),
        {"A": 5, "B": b, compute_stable_node_id(["A", "B"]): 7}, **kwargs)


DOMAIN = (4.5, 13.0)


def payload(d, **kwargs):
    return _build_payload(d, opacity=0.9, baseline_y=None,
        reverse_colorscale=False, curtain_color_mode="branch",
        trait_axis_scale=1, tip_label_offset=None, show_tip_labels=True,
        show_centerline=True, centerline_color="trait", background="white",
        camera_preset="elife", **kwargs)


@pytest.mark.parametrize("offset", [0, 4])
def test_fixed_range_both_renderers(offset):
    d = data(trait_display_offset=offset)
    fig = build_figure(d, trait_range=DOMAIN)
    mesh = next(t for t in fig.data if t.name == "Branch Curtains")
    assert tuple(fig.layout.scene.yaxis.range) == pytest.approx((4.5-offset, 13-offset))
    assert (mesh.cmin, mesh.cmax) == pytest.approx((4.5-offset, 13-offset))
    assert fig.layout.scene.yaxis.ticktext[0] == "4.5"
    assert fig.layout.scene.yaxis.ticktext[-1] == "13"
    assert min(mesh.y) == pytest.approx(4.5-offset)
    p = payload(d, trait_range=DOMAIN)
    assert p["colorbar"]["raw_min"] == 4.5
    assert p["colorbar"]["raw_max"] == 13
    assert [p["axes"]["y_axis"]["ticks"][i]["text"] for i in (0,-1)] == ["4.5","13"]
    other = payload(data(11, trait_display_offset=offset), trait_range=DOMAIN)
    assert p["axes"] == other["axes"]
    assert p["colorbar"] == other["colorbar"]
    assert next(n for n in p["nodes"] if n["label"] == "A") == next(n for n in other["nodes"] if n["label"] == "A")


@pytest.mark.parametrize("domain", [(13,4.5), (4.5,4.5), (float("nan"),13), (5.1,13), (4.5,8)])
def test_invalid_ranges_rejected(domain):
    for render in (build_figure, payload):
        with pytest.raises(ValueError, match="trait_range"):
            render(data(), trait_range=domain)


def test_cli_accepts_raw_bounds():
    args = build_parser().parse_args(["plot","-t","tree.nwk","-v","values.csv","-o","out.html","--trait-range","4.5","13"])
    assert args.trait_range == [4.5,13]


def test_custom_raw_color_anchors_match_both_renderers():
    d = data()
    d.colorscale = [[0.0, "#B2182B"], [3.5 / 8.5, "#65CF60"],
                    [5.5 / 8.5, "#2563EB"], [1.0, "#173B99"]]
    fig = build_figure(d, trait_range=DOMAIN)
    mesh = next(t for t in fig.data if t.name == "Branch Curtains")
    assert list(map(tuple, mesh.colorscale)) == list(map(tuple, d.colorscale))
    p = payload(d, trait_range=DOMAIN)
    assert p["colorbar"]["colors"][0] == pytest.approx([178/255,24/255,43/255])
    assert p["colorbar"]["colors"][-1] == pytest.approx([23/255,59/255,153/255])
    # A branch whose trait is exactly 10 maps to the specified blue anchor.
    from phylo3d_trait.four_layer_renderer import _sample_colors
    blue = _sample_colors([10], d.colorscale, 4.5, 13, False)[0]
    assert blue == pytest.approx([37/255,99/255,235/255], abs=0.02)


def test_cli_parses_color_anchors():
    args = build_parser().parse_args([
        "plot", "-t", "tree.nwk", "-v", "values.csv", "-o", "out.html",
        "--trait-range", "4.5", "13",
        "--color-anchor", "4.5", "#B2182B",
        "--color-anchor", "13", "#173B99",
    ])
    assert args.color_anchor == [["4.5", "#B2182B"], ["13", "#173B99"]]
