import pytest

from phylo3d_trait.cli import build_parser
from phylo3d_trait.four_layer_renderer import (
    FOUR_LAYER_PEELS,
    _build_payload,
    _validate_opacity,
    write_four_layer_html,
)
from phylo3d_trait.renderer import build_plot_data
from phylo3d_trait.tree import compute_stable_node_id, parse_tree


def _data():
    tree = parse_tree("(A:10,B:10);")
    root = compute_stable_node_id(["A", "B"])
    return build_plot_data(
        tree,
        {"A": 5.0, "B": 9.0, root: 7.0},
        num_segments=4,
        baseline_y=0.0,
        trait_display_offset=4.0,
    )


def test_fixed_four_layer_contract_at_max_transparency():
    payload = _build_payload(
        _data(),
        opacity=0.5,
        baseline_y=0.0,
        reverse_colorscale=True,
        curtain_color_mode="branch",
        trait_axis_scale=0.5,
        tip_label_offset=0.03,
        show_tip_labels=True,
        show_centerline=True,
        centerline_color="trait",
        background="white",
        camera_preset="elife",
    )

    assert FOUR_LAYER_PEELS == 4
    assert payload["peel_layers"] == 4
    assert payload["terminal_layer"] == 4
    assert payload["opacity"] == pytest.approx(0.5)
    assert payload["transparency"] == pytest.approx(0.5)
    assert payload["max_omitted_transmittance"] == pytest.approx(0.5 ** 4)
    assert payload["stats"]["triangles"] > 0
    assert len(payload["mesh"]["positions"]) // 3 == len(payload["mesh"]["colors"]) // 3


@pytest.mark.parametrize("value", [0.0, 0.49, -1.0, 1.01, float("inf")])
def test_four_layer_opacity_rejects_unsupported_values(value):
    with pytest.raises(ValueError):
        _validate_opacity(value)


@pytest.mark.parametrize("value", [0.5, 0.7, 0.9, 1.0])
def test_four_layer_opacity_accepts_supported_values(value):
    assert _validate_opacity(value) == pytest.approx(value)


def test_generated_html_uses_fragment_peeling_not_trace_sorting(tmp_path):
    out = tmp_path / "four_layer.html"
    payload = write_four_layer_html(
        _data(),
        out,
        opacity=0.7,
        baseline_y=0.0,
        reverse_colorscale=True,
        curtain_color_mode="branch",
        trait_axis_scale=0.5,
        tip_label_offset=0.03,
        centerline_color="trait",
    )
    html = out.read_text(encoding="utf-8")

    assert payload["max_omitted_transmittance"] == pytest.approx(0.3 ** 4)
    assert "const MAX_PEEL_LAYERS=4;" in html
    assert "if(d.a>0.0)o=vec4(d.rgb,1.0)" in html
    assert "uPrevDepth" in html
    assert "gl_FragCoord.z" in html
    assert "Plotly.moveTraces" not in html
    assert "nearest-corner" not in html
    assert "gl.objects" not in html


def test_cli_exposes_four_layer_backend():
    parser = build_parser()
    args = parser.parse_args(
        [
            "plot",
            "--tree",
            "tree.nwk",
            "--values",
            "values.csv",
            "--output",
            "out.html",
            "--renderer",
            "four-layer",
            "--opacity",
            "0.7",
        ]
    )
    assert args.renderer == "four-layer"
    assert args.opacity == pytest.approx(0.7)


def test_generated_html_clears_samplers_before_peel_and_performs_symmetric_cleanup(tmp_path):
    out = tmp_path / "four_layer_cleanup.html"
    write_four_layer_html(
        _data(),
        out,
        opacity=0.7,
        baseline_y=0.0,
    )
    html = out.read_text(encoding="utf-8")

    # Guard against WebGL feedback loop (GL_INVALID_OPERATION 1282):
    # Must unbind TEXTURE0 before entering peel loop
    assert "gl.activeTexture(gl.TEXTURE0);gl.bindTexture(gl.TEXTURE_2D,null);" in html
    # Must perform symmetric cleanup after line draw and at render exit
    assert "gl.bindFramebuffer(gl.FRAMEBUFFER,null);" in html
    assert "gl.bindVertexArray(null);" in html


def test_four_layer_axis_payload():
    payload = _build_payload(
        _data(),
        opacity=0.7,
        baseline_y=0.0,
        reverse_colorscale=True,
        curtain_color_mode="branch",
        trait_axis_scale=0.5,
        tip_label_offset=0.03,
        show_tip_labels=True,
        show_centerline=True,
        centerline_color="trait",
        background="white",
        camera_preset="elife",
    )

    assert "axes" in payload
    axes = payload["axes"]
    assert "y_axis" in axes
    assert "z_axis" in axes
    assert "x_axis" in axes
    assert axes["x_axis"]["show_numeric_labels"] is False

    y_axis = axes["y_axis"]
    assert y_axis["title"] == "Trait value"
    assert len(y_axis["ticks"]) >= 2
    # Verify Y raw labels are raw scientific traits (not corrupted by trait_display_offset 4.0)
    raw_texts = [t["text"] for t in y_axis["ticks"]]
    # In _data(), raw traits are 5.0, 7.0, 9.0; with baseline 0.0 (raw 4.0), raw ticks must include '4', '5', '9'
    assert "4" in raw_texts
    assert "5" in raw_texts
    assert "9" in raw_texts

    # For display Y = 1.0 (val == 1.0), text must be '5'
    tick_disp_1 = next((t for t in y_axis["ticks"] if abs(t["val"] - 1.0) < 1e-4), None)
    assert tick_disp_1 is not None
    assert tick_disp_1["text"] == "5"

    z_axis = axes["z_axis"]
    assert z_axis["title"] == "Time before present"
    assert len(z_axis["ticks"]) >= 2
    z_texts = [t["text"] for t in z_axis["ticks"]]
    # Root age is 10.0, present is 0.0
    assert "0" in z_texts
    assert "10" in z_texts


def test_four_layer_hover_payload():
    payload = _build_payload(
        _data(),
        opacity=0.7,
        baseline_y=0.0,
        reverse_colorscale=True,
        curtain_color_mode="branch",
        trait_axis_scale=0.5,
        tip_label_offset=0.03,
        show_tip_labels=True,
        show_centerline=True,
        centerline_color="trait",
        background="white",
        camera_preset="elife",
    )

    assert "nodes" in payload
    nodes = payload["nodes"]
    assert len(nodes) == 3

    tips = [n for n in nodes if n["is_tip"]]
    internals = [n for n in nodes if not n["is_tip"]]
    assert len(tips) == 2
    assert len(internals) == 1

    for tip in tips:
        assert "label" in tip and tip["label"] in ["A", "B"]
        assert "node_id" in tip and tip["node_id"] in ["A", "B"]
        assert "raw_trait" in tip and tip["raw_trait"] in [5.0, 9.0]
        assert "time" in tip and tip["time"] == pytest.approx(0.0)
        assert "x" in tip and isinstance(tip["x"], float)
        assert len(tip["position"]) == 3
        assert len(tip["baseline_pos"]) == 3

    internal = internals[0]
    assert "node_id" in internal and internal["node_id"].startswith("clade:")
    assert internal["raw_trait"] == pytest.approx(7.0)
    assert internal["time"] == pytest.approx(10.0)
    assert isinstance(internal["x"], float)
    assert "descendants" in internal
    assert internal["descendants"].startswith("Descendants (2 tips):")
    assert "A" in internal["descendants"] and "B" in internal["descendants"]


def test_four_layer_generated_html_static_features(tmp_path):
    out = tmp_path / "four_layer_features.html"
    write_four_layer_html(
        _data(),
        out,
        opacity=0.7,
        baseline_y=0.0,
        reverse_colorscale=True,
        curtain_color_mode="branch",
        trait_axis_scale=0.5,
        tip_label_offset=0.03,
        centerline_color="trait",
    )
    html = out.read_text(encoding="utf-8")

    # Axes overlay
    assert '<svg id="axes">' in html
    assert "updateAxes" in html
    assert "svgYAxis" in html
    assert "svgZAxis" in html
    assert "frontAxisCorner" in html
    assert "outward2D" in html
    assert "svgYTicks" in html
    assert "svgZTicks" in html

    # Node picking and tooltip DOM
    assert '<div id="tooltip">' in html
    assert "updateHover" in html
    assert "projectedNodes" in html
    assert "hoverMarker" in html
    assert "hoverGuide" in html

    # Camera-aware label anchor
    assert "const eyeX=Math.cos(pitch)*Math.sin(yaw);" in html
    assert 'const tx=eyeX<0?"translate(calc(-100% - 3px),-50%)":"translate(3px,-50%)";' in html
    assert "e.style.transform=tx" in html

    # Guard against forbidden Plotly workarounds
    assert "Plotly.moveTraces" not in html
    assert "nearest-corner" not in html
    assert "gl.objects" not in html


def test_four_layer_axes_and_hover_visibility_config():
    data = _data()
    # 1. Defaults
    payload_default = _build_payload(
        data,
        opacity=0.7,
        baseline_y=0.0,
        reverse_colorscale=True,
        curtain_color_mode="branch",
        trait_axis_scale=0.5,
        tip_label_offset=0.03,
        show_tip_labels=True,
        show_centerline=True,
        centerline_color="trait",
        background="white",
        camera_preset="elife",
    )
    assert payload_default["axes"]["show_x"] is True
    assert payload_default["axes"]["show_y"] is True
    assert payload_default["axes"]["show_z"] is True
    assert payload_default["hover"]["show_tip"] is True
    assert payload_default["hover"]["show_internal"] is True

    # 2. Disabled
    payload_disabled = _build_payload(
        data,
        opacity=0.7,
        baseline_y=0.0,
        reverse_colorscale=True,
        curtain_color_mode="branch",
        trait_axis_scale=0.5,
        tip_label_offset=0.03,
        show_tip_labels=True,
        show_centerline=True,
        centerline_color="trait",
        background="white",
        camera_preset="elife",
        show_x_axis=False,
        show_y_axis=False,
        show_z_axis=False,
        show_tip_hover=False,
        show_internal_hover=False,
    )
    assert payload_disabled["axes"]["show_x"] is False
    assert payload_disabled["axes"]["show_y"] is False
    assert payload_disabled["axes"]["show_z"] is False
    assert payload_disabled["hover"]["show_tip"] is False
    assert payload_disabled["hover"]["show_internal"] is False


def test_four_layer_display_flags_do_not_alter_geometry_or_metadata():
    data = _data()
    p_on = _build_payload(
        data,
        opacity=0.7,
        baseline_y=0.0,
        reverse_colorscale=True,
        curtain_color_mode="branch",
        trait_axis_scale=0.5,
        tip_label_offset=0.03,
        show_tip_labels=True,
        show_centerline=True,
        centerline_color="trait",
        background="white",
        camera_preset="elife",
        show_x_axis=True,
        show_y_axis=True,
        show_z_axis=True,
        show_tip_hover=True,
        show_internal_hover=True,
    )
    p_off = _build_payload(
        data,
        opacity=0.7,
        baseline_y=0.0,
        reverse_colorscale=True,
        curtain_color_mode="branch",
        trait_axis_scale=0.5,
        tip_label_offset=0.03,
        show_tip_labels=True,
        show_centerline=True,
        centerline_color="trait",
        background="white",
        camera_preset="elife",
        show_x_axis=False,
        show_y_axis=False,
        show_z_axis=False,
        show_tip_hover=False,
        show_internal_hover=False,
    )

    # Geometry must be completely invariant
    assert p_on["mesh"] == p_off["mesh"]
    assert p_on["centerline"] == p_off["centerline"]
    assert p_on["stats"] == p_off["stats"]
    assert p_on["opacity"] == p_off["opacity"]
    assert p_on["camera_eye"] == p_off["camera_eye"]

    # Scientific node metadata and trait values must be invariant
    assert p_on["nodes"] == p_off["nodes"]





def test_four_layer_toolbar_exports_hybrid_svg_and_png(tmp_path):
    out = tmp_path / "four_layer_export.html"
    write_four_layer_html(
        _data(),
        out,
        opacity=0.7,
        baseline_y=0.0,
        reverse_colorscale=True,
        curtain_color_mode="branch",
        trait_axis_scale=0.5,
        tip_label_offset=0.03,
        centerline_color="trait",
    )
    html = out.read_text(encoding="utf-8")

    assert 'id="toolbar"' in html
    assert 'id="reset-view"' in html
    assert 'id="download-png"' in html
    assert 'id="download-svg"' in html
    assert "function currentExportSvg()" in html
    assert 'canvas.toDataURL("image/png")' in html
    assert '<image href="' in html
    assert "function exportSvg()" in html
    assert "function exportPng()" in html


def test_four_layer_axes_do_not_draw_box_frame():
    payload = _build_payload(
        _data(),
        opacity=0.7,
        baseline_y=0.0,
        reverse_colorscale=True,
        curtain_color_mode="branch",
        trait_axis_scale=0.5,
        tip_label_offset=0.03,
        show_tip_labels=True,
        show_centerline=True,
        centerline_color="trait",
        background="white",
        camera_preset="elife",
    )
    axes = payload["axes"]
    assert "frame_lines" not in axes
    assert axes["y_axis"]["title"] == "Trait value"
    assert axes["z_axis"]["title"] == "Time before present"
    assert axes["x_axis"]["visible"] is False


@pytest.mark.parametrize("projection,strength,expected", [
    ("orthographic", None, 0), ("perspective", None, 20),
    ("perspective", 0, 0), ("perspective", 100, 100),
])
def test_projection_is_camera_only(tmp_path, projection, strength, expected):
    data = _data()
    original = write_four_layer_html(data, tmp_path / "original.html", centerline_color="#000000")
    out = tmp_path / "projection.html"
    changed = write_four_layer_html(
        data, out, centerline_color="#000000",
        projection=projection, perspective_strength=strength,
    )
    assert changed["perspective_strength"] == expected
    assert {k: v for k, v in changed.items() if k != "perspective_strength"} == {
        k: v for k, v in original.items() if k != "perspective_strength"
    }
    assert set(changed["centerline"]["colors"]) == {0.0}
    assert 'id="perspective-strength"' in out.read_text(encoding="utf-8")


@pytest.mark.parametrize("kwargs", [
    {"projection": "unknown"}, {"perspective_strength": 20},
    *[{"projection": "perspective", "perspective_strength": x}
      for x in [-1, 101, 2.5, float("nan"), True]],
])
def test_invalid_projection_options(tmp_path, kwargs):
    with pytest.raises(ValueError):
        write_four_layer_html(_data(), tmp_path / "invalid.html", **kwargs)


def test_camera_projection_math_in_generated_javascript(tmp_path):
    """Execute the renderer's real MVP math, not a duplicate Python projection."""
    import json
    import shutil
    import subprocess

    node = shutil.which("node")
    if not node:
        pytest.skip("Node.js is required for the JavaScript camera-matrix test")
    out = tmp_path / "math.html"
    payload = write_four_layer_html(_data(), out, projection="perspective")
    html = out.read_text(encoding="utf-8")
    code = html[html.index("function norm(v)"):html.index("const axesSvg=")]
    harness = """
const assert=require("node:assert/strict");
const document={getElementById:()=>({value:"",textContent:""})};
const canvas={width:1000,height:800};
"""
    script = harness + "const DATA=" + json.dumps(payload) + ";\n" + code + """
yaw=0;pitch=0;
function width(z){const m=mvp();return project(m,[.5,0,z])[0]-project(m,[-.5,0,z])[0]}
perspectiveStrength=0;
assert.ok(Math.abs(width(1)-width(-1))<1e-7);
for(const s of [1,20,100]){
    perspectiveStrength=s;
    assert.ok(width(1)>width(-1));
    for(const y of [0,1,2,3,4,5,6]){
        yaw=y;
        for(const p of [-1.45,0,1.45]){
            pitch=p;
            const m=mvp();
            for(const x of DATA.nodes){
                const q=project(m,x.position);
                assert.ok(q.every(Number.isFinite));
                assert.ok(q[2]>-1 && q[2]<1);
            }
        }
    }
    yaw=0;pitch=0;
}
perspectiveStrength=20;const weak=width(1)/width(-1);
perspectiveStrength=100;assert.ok(width(1)/width(-1)>weak);
// Independent world-axis controls must scale about the scene center without
// changing the orthographic size of the other axis or the time coordinates.
perspectiveStrength=0; yaw=0; pitch=0;
const before=mvp(),point=[.3,.4,.5],old=project(before,point);
treeScale=2*initialTreeScale;traitScale=.5*initialTraitScale;
const after=mvp(),current=project(after,point);
assert.ok(Math.abs(current[0]-2*old[0])<1e-7);
assert.ok(Math.abs(current[1]-.5*old[1])<1e-7);
assert.ok(Math.abs(current[2]-old[2])<1e-7);
for(const s of [0,20,100]){
    perspectiveStrength=s;
    for(const y of [0,1,2,3,4,5,6]){
        yaw=y;
        for(const p of [-1.45,0,1.45]){
            pitch=p;treeScale=4;traitScale=4;
            const m=mvp();
            for(const x of DATA.nodes){
                const q=project(m,x.position);
                assert.ok(q.every(Number.isFinite));
                assert.ok(q[2]>-1 && q[2]<1);
            }
        }
    }
}

"""
    subprocess.run([node, "-e", script], check=True, capture_output=True, text=True)


def test_axis_scales_preserve_scientific_payload(tmp_path):
    data = _data()
    original = write_four_layer_html(data, tmp_path / "normal.html")
    out = tmp_path / "scaled.html"
    scaled = write_four_layer_html(data, out, tree_axis_scale=1.8, trait_axis_scale=0.7)
    factors = [1.8, 0.7, 1]
    for mesh in ("mesh", "centerline"):
        assert scaled[mesh]["positions"] == pytest.approx(
            [p * factors[i % 3] for i, p in enumerate(original[mesh]["positions"])]
        )
        assert {k:v for k,v in scaled[mesh].items() if k != "positions"} == {
            k:v for k,v in original[mesh].items() if k != "positions"
        }
    for a,b in zip(original["nodes"], scaled["nodes"]):
        assert {k:v for k,v in a.items() if k not in ("position","baseline_pos")} == {
            k:v for k,v in b.items() if k not in ("position","baseline_pos")
        }
        for field in ("position", "baseline_pos"):
            assert b[field] == pytest.approx([p*f for p,f in zip(a[field],factors)])
    assert original["colorbar"] == scaled["colorbar"]
    for axis in ("y_axis", "z_axis"):
        assert [(t["val"],t["text"]) for t in original["axes"][axis]["ticks"]] == [
            (t["val"],t["text"]) for t in scaled["axes"][axis]["ticks"]
        ]
    assert 'id="tree-width"' in out.read_text(encoding="utf-8")
    assert 'id="trait-height"' in out.read_text(encoding="utf-8")
