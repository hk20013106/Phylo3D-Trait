"""Command line interface for Phylo3D-Trait.

Commands:
  plot: Render interactive 3D phylogenetic tree with continuous trait evolution to HTML.
  template-values: Generate a CSV template of all tips and ancestral clades with stable IDs.
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

from phylo3d_trait.io import load_trait_values
from phylo3d_trait.four_layer_renderer import write_four_layer_html
from phylo3d_trait.renderer import build_figure, build_plot_data
from phylo3d_trait.template import generate_template_csv
from phylo3d_trait.tree import parse_tree


def _positive_finite_float(value: str) -> float:
    """Argparse type: strictly positive finite float, rejected loudly otherwise."""
    try:
        parsed = float(value)
    except ValueError as err:
        raise argparse.ArgumentTypeError(f"{value!r} is not a valid number") from err
    if not math.isfinite(parsed) or parsed <= 0:
        raise argparse.ArgumentTypeError(
            f"{value!r} is invalid: value must be a finite number > 0"
        )
    return parsed


def _non_negative_finite_float(value: str) -> float:
    """Argparse type: finite float >= 0, rejected loudly otherwise."""
    try:
        parsed = float(value)
    except ValueError as err:
        raise argparse.ArgumentTypeError(f"{value!r} is not a valid number") from err
    if not math.isfinite(parsed) or parsed < 0:
        raise argparse.ArgumentTypeError(
            f"{value!r} is invalid: value must be a finite number >= 0"
        )
    return parsed


def build_parser() -> argparse.ArgumentParser:
    """Construct command-line argument parser."""
    parser = argparse.ArgumentParser(
        prog="phylo3d-trait",
        description="Universal interactive 3D phylogenetic tree tool with continuous trait evolution.",
    )
    subparsers = parser.add_subparsers(dest="command", required=True, help="Subcommand to run")

    # 1. 'plot' command
    plot_parser = subparsers.add_parser("plot", help="Generate interactive 3D HTML plot")
    plot_parser.add_argument(
        "--tree", "-t", required=True, type=str, help="Path to Newick or Nexus tree file"
    )
    plot_parser.add_argument(
        "--values", "-v", required=True, type=str, help="Path to CSV/TSV containing trait values"
    )
    plot_parser.add_argument(
        "--output", "-o", required=True, type=str, help="Path to save output standalone HTML file"
    )
    plot_parser.add_argument(
        "--title", type=str, default=None, help="Plot title"
    )
    plot_parser.add_argument(
        "--renderer", choices=["plotly", "four-layer"], default="plotly",
        help=(
            "Rendering backend (default: plotly). four-layer uses fixed four-layer "
            "per-fragment depth peeling and supports opacity 0.5..1.0."
        ),
    )
    plot_parser.add_argument(
        "--colorscale", type=str, default="Turbo", help="Plotly colorscale name (default: Turbo)"
    )
    plot_parser.add_argument(
        "--reverse-colorscale", action="store_true",
        help="Reverse only the color mapping; trait heights and scientific values are unchanged"
    )
    plot_parser.add_argument(
        "--curtain-color-mode", type=str, default="height", choices=["height", "branch"],
        help=(
            "Curtain coloring mode: 'height' keeps the historical vertical gradient; "
            "'branch' projects each local branch trait color vertically to the baseline"
        )
    )
    plot_parser.add_argument(
        "--segments", "-s", type=int, default=10, help="Number of interpolation segments per branch (default: 10)"
    )
    plot_parser.add_argument(
        "--branch-width", type=float, default=1.0, help="Line width for 3D branch top outlines (default: 1.0)"
    )
    plot_parser.add_argument(
        "--no-labels", action="store_true", help="Do not render text labels for tips"
    )
    plot_parser.add_argument(
        "--baseline-y", type=float, default=None, help="Custom baseline Y trait plane height"
    )
    plot_parser.add_argument(
        "--baseline-raw-value", type=float, default=None,
        help="Custom numeric scientific trait label to display at baseline Y (default: raw_trait_max + 2 for reverse transform)"
    )
    plot_parser.add_argument(
        "--trait-display-range", nargs=2, type=float, default=None, metavar=("START", "END"),
        help="Linearly remap raw trait values [min, max] to custom display range [START, END] (e.g. 13 5)"
    )
    plot_parser.add_argument(
        "--trait-range", nargs=2, type=float, default=None, metavar=("MIN", "MAX"),
        help="Fixed raw trait axis and color range; baseline becomes MIN. Values outside the range are rejected."
    )
    plot_parser.add_argument(
        "--color-anchor", nargs=2, action="append", metavar=("RAW_VALUE", "COLOR"),
        help=("Place a color at a raw trait value within --trait-range; repeat at least twice "
              "and include both range endpoints to define nonlinear color mapping.")
    )
    plot_parser.add_argument(
        "--trait-display-offset", type=float, default=None,
        help="Display offset subtracted from raw trait (display_trait = raw_trait - OFFSET). Maps raw trait = OFFSET to display Y = 0."
    )
    plot_parser.add_argument(
        "--opacity", type=float, default=1.0, help="Opacity for curtain meshes (0.0 - 1.0, default: 1.0)"
    )
    plot_parser.add_argument(
        "--trait-axis-scale", type=_positive_finite_float, default=1.0,
        help=(
            "Visual scale factor for the Trait (Y) axis aspect ratio only (default: 1.0). "
            "Purely visual: scientific trait values, ticks, hover values, colors, "
            "time-before-present and tree-layout geometry are unchanged. "
            "e.g. 0.5 halves the Trait visual height."
        )
    )
    plot_parser.add_argument(
        "--tree-axis-scale", type=_positive_finite_float, default=1.0,
        help="Visual scale factor for the Tree Layout (X) axis only (default: 1.0)."
    )
    plot_parser.add_argument(
        "--tip-label-offset", type=_non_negative_finite_float, default=None,
        help=(
            "Outward offset of terminal species labels beyond the present plane, "
            "as a fraction of the Time-before-present span (default: 0.03). "
            "0.0 keeps labels exactly on the present plane."
        )
    )
    plot_parser.add_argument(
        "--no-mesh", action="store_true", help="Disable continuous curtain mesh surfaces"
    )
    plot_parser.add_argument(
        "--no-centerline", action="store_true", help="Disable branch top centerline outlines"
    )
    plot_parser.add_argument(
        "--centerline-color", type=str, default="dark", help="Centerline color ('dark', 'trait', or CSS color)"
    )
    plot_parser.add_argument(
        "--background", type=str, default="white", choices=["white", "transparent"],
        help="Background style ('white' or 'transparent', default: 'white')"
    )
    plot_parser.add_argument(
        "--camera-preset", type=str, default="elife", choices=["elife", "root_front", "tips_front"],
        help="Initial camera viewing preset (default: 'elife')"
    )
    plot_parser.add_argument(
        "--projection", choices=["orthographic", "perspective"], default="orthographic",
        help="Camera projection (default: orthographic; perspective adds near/far scaling)"
    )
    plot_parser.add_argument(
        "--perspective-strength", type=int, choices=range(101), metavar="0-100", default=None,
        help="Four-layer perspective strength (default: 20 with --projection perspective; 0 = orthographic)"
    )
    plot_parser.add_argument(
        "--show-node-markers", action="store_true", help="Render diamond markers at ancestral nodes (default: False)"
    )
    plot_parser.add_argument(
        "--no-x-axis", action="store_true", help="Hide Tree Layout (X) axis line, grid, and frame lines"
    )
    plot_parser.add_argument(
        "--no-y-axis", action="store_true", help="Hide Trait value (Y) axis line, ticks, labels, and title"
    )
    plot_parser.add_argument(
        "--no-z-axis", action="store_true", help="Hide Time before present (Z) axis line, ticks, labels, and title"
    )
    plot_parser.add_argument(
        "--no-tip-hover", action="store_true", help="Disable interactive hover tooltip and indicator on terminal tip taxa"
    )
    plot_parser.add_argument(
        "--no-internal-hover", action="store_true", help="Disable interactive hover tooltip and indicator on internal ancestral nodes"
    )

    # 2. 'template-values' command
    tpl_parser = subparsers.add_parser(
        "template-values", help="Generate CSV template listing all tip and ancestral node IDs"
    )
    tpl_parser.add_argument(
        "--tree", "-t", required=True, type=str, help="Path to Newick or Nexus tree file"
    )
    tpl_parser.add_argument(
        "--output", "-o", required=True, type=str, help="Path to save template CSV file"
    )
    tpl_parser.add_argument(
        "--default-val", type=str, default="", help="Default placeholder for trait column (default: '')"
    )

    return parser


def run_plot(args: argparse.Namespace) -> int:
    """Execute plot subcommand."""
    tree_path = Path(args.tree)
    if not tree_path.exists():
        print(f"Error: Tree file not found at '{tree_path}'", file=sys.stderr)
        return 1

    values_path = Path(args.values)
    if not values_path.exists():
        print(f"Error: Trait values file not found at '{values_path}'", file=sys.stderr)
        return 1

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    try:
        if args.perspective_strength is not None and (
            args.renderer != "four-layer" or args.projection != "perspective"
        ):
            raise ValueError("--perspective-strength requires --renderer four-layer --projection perspective")
        tree = parse_tree(tree_path)
        traits = load_trait_values(values_path)
        plot_data = build_plot_data(
            tree_input=tree,
            trait_values=traits,
            num_segments=args.segments,
            colorscale=args.colorscale,
            title=args.title if args.title else "3D Phylogenetic Tree with Continuous Trait Evolution",
            baseline_y=args.baseline_y,
            trait_display_range=args.trait_display_range,
            baseline_raw_value=args.baseline_raw_value,
            trait_display_offset=args.trait_display_offset,
        )
        if args.color_anchor:
            if args.trait_range is None:
                raise ValueError("--color-anchor requires --trait-range MIN MAX")
            if len(args.color_anchor) < 2:
                raise ValueError("at least two --color-anchor entries are required")
            from plotly.colors import validate_colors
            lo, hi = args.trait_range
            parsed = []
            for raw_text, color in args.color_anchor:
                raw_value = float(raw_text)
                if not math.isfinite(raw_value) or raw_value < lo or raw_value > hi:
                    raise ValueError(f"color anchor value {raw_text!r} must be within trait range [{lo}, {hi}]")
                try:
                    validate_colors([color])
                except Exception as err:
                    raise ValueError(f"invalid color for anchor {raw_text!r}: {color!r}") from err
                parsed.append((raw_value, color))
            if any(parsed[i][0] >= parsed[i + 1][0] for i in range(len(parsed) - 1)):
                raise ValueError("--color-anchor values must be provided in strictly increasing order")
            if parsed[0][0] != lo or parsed[-1][0] != hi:
                raise ValueError("--color-anchor must include both --trait-range endpoints")
            plot_data.colorscale = [[(value - lo) / (hi - lo), color] for value, color in parsed]
        if args.renderer == "four-layer":
            if args.no_mesh:
                raise ValueError(
                    "--renderer four-layer requires curtain meshes; remove --no-mesh"
                )
            payload = write_four_layer_html(
                plot_data=plot_data,
                output_path=out_path,
                opacity=args.opacity,
                baseline_y=args.baseline_y,
                reverse_colorscale=args.reverse_colorscale,
                curtain_color_mode=args.curtain_color_mode,
                trait_axis_scale=args.trait_axis_scale,
                tree_axis_scale=args.tree_axis_scale,
                trait_range=args.trait_range,
                tip_label_offset=args.tip_label_offset,
                show_tip_labels=not args.no_labels,
                show_centerline=not args.no_centerline,
                centerline_color=args.centerline_color,
                background=args.background,
                camera_preset=args.camera_preset,
                projection=args.projection,
                perspective_strength=args.perspective_strength,
                show_x_axis=not args.no_x_axis,
                show_y_axis=not args.no_y_axis,
                show_z_axis=not args.no_z_axis,
                show_tip_hover=not args.no_tip_hover,
                show_internal_hover=not args.no_internal_hover,
            )
            print(
                "Four-layer renderer: "
                f"{payload['stats']['triangles']} triangles, "
                "4 peel layers, omitted transmittance <= "
                f"{payload['max_omitted_transmittance'] * 100:.2f}%"
            )
        else:
            fig = build_figure(
                plot_data=plot_data,
                title=args.title,
                branch_width=args.branch_width,
                show_tip_labels=not args.no_labels,
                show_mesh=not args.no_mesh,
                mesh_opacity=args.opacity,
                show_centerline=not args.no_centerline,
                centerline_color=args.centerline_color,
                baseline_y=args.baseline_y,
                baseline_raw_value=args.baseline_raw_value,
                show_node_markers=args.show_node_markers,
                background=args.background,
                camera_preset=args.camera_preset,
                projection=args.projection,
                reverse_colorscale=args.reverse_colorscale,
                curtain_color_mode=args.curtain_color_mode,
                trait_axis_scale=args.trait_axis_scale,
                tree_axis_scale=args.tree_axis_scale,
                trait_range=args.trait_range,
                tip_label_offset=args.tip_label_offset,
                show_x_axis=not args.no_x_axis,
                show_y_axis=not args.no_y_axis,
                show_z_axis=not args.no_z_axis,
                show_tip_hover=not args.no_tip_hover,
                show_internal_hover=not args.no_internal_hover,
            )
            fig.write_html(str(out_path), include_plotlyjs="cdn", full_html=True)
        print(f"Successfully generated 3D phylogenetic visualization: {out_path}")
        return 0
    except Exception as e:
        print(f"Error during plotting: {e}", file=sys.stderr)
        return 1


def run_template(args: argparse.Namespace) -> int:
    """Execute template-values subcommand."""
    tree_path = Path(args.tree)
    if not tree_path.exists():
        print(f"Error: Tree file not found at '{tree_path}'", file=sys.stderr)
        return 1

    out_path = Path(args.output)
    try:
        generate_template_csv(
            tree_input=tree_path,
            output_path=out_path,
            default_value=args.default_val,
        )
        print(f"Successfully generated template CSV: {out_path}")
        return 0
    except Exception as e:
        print(f"Error generating template: {e}", file=sys.stderr)
        return 1


def main(argv: list[str] | None = None) -> int:
    """Main CLI entry point."""
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "plot":
        return run_plot(args)
    elif args.command == "template-values":
        return run_template(args)
    else:
        parser.print_help()
        return 1


if __name__ == "__main__":
    sys.exit(main())
