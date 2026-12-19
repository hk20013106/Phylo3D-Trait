# Phylo3D-Trait: Deep-Time Macroevolutionary 3D Trait Visualization

[![PyPI](https://img.shields.io/pypi/v/phylo3d-trait.svg)](https://pypi.org/project/phylo3d-trait/)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Latest Release](https://img.shields.io/github/v/release/hk20013106/Phylo3D-Trait)](https://github.com/hk20013106/Phylo3D-Trait/releases/latest)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23044881.svg)](https://doi.org/10.5281/zenodo.23044881)
[![CI](https://github.com/hk20013106/Phylo3D-Trait/actions/workflows/tests.yml/badge.svg)](https://github.com/hk20013106/Phylo3D-Trait/actions/workflows/tests.yml)
[![WebGL2 OIT](https://img.shields.io/badge/WebGL2-Order--Independent%20Transparency-purple.svg)]()

**Interactive 3D visualization of continuous trait evolution on phylogenetic trees.**

Phylo3D-Trait is a Python CLI and library for mapping continuous phenotypic, physiological, morphological, genomic, or other quantitative traits onto phylogenetic trees in interactive 3D. For dated trees, evolutionary time is shown explicitly along the Z axis.

**Input:** a Newick/Nexus phylogeny plus CSV/TSV values for terminal and ancestral nodes.  
**Output:** a standalone, offline-viewable WebGL2 HTML visualization combining phylogenetic topology, divergence time, continuous trait trajectories, ancestral-state estimates, interactive node inspection, and publication-quality PNG/SVG export.

Phylo3D-Trait is designed for **macroevolution, phylogenetic comparative biology, continuous-trait evolution, ancestral-state visualization, and scientific 3D phylogenetic visualization**. It visualizes supplied ancestral-state estimates; it does **not** infer phylogenies, date trees, or perform ancestral-state reconstruction (ASR). Results from workflows such as `phytools::fastAnc()`, `ape::ace()`, Brownian-motion models, or OU models can be supplied as node values.

Generates publication-oriented orthogonal rectangular phylograms with vertical curtain meshes. The recommended Four-Layer WebGL2 renderer uses bounded depth peeling for order-independent transparency while remaining self-contained in a single HTML file.

<p align="center">
  <img src="docs/assets/preview_eulipotyphla.png" alt="Phylo3D-Trait Interactive 3D Visualization (0.2 Transparency / Opacity 0.8)" width="95%">
</p>
<p align="center"><em>Eulipotyphla (38 species) renderer preview at 0.2 transparency (<code>--opacity 0.8</code>), featuring adaptive front-facing axes and camera-aware outward labels. See the <a href="examples/eulipotyphla/">Eulipotyphla example</a> for the scientific data-provenance workflow.</em></p>

> 🌐 **Project site**: https://hk20013106.github.io/Phylo3D-Trait/  
> 🚀 **Step-by-step Tutorial**: [installation → inputs → ancestral node IDs → run](https://hk20013106.github.io/Phylo3D-Trait/tutorial.html)  
> 📖 **User & AI Agent Manual**: [`docs/PHYLO3D_TRAIT_USAGE_GUIDE.md`](docs/PHYLO3D_TRAIT_USAGE_GUIDE.md)  
> 🐛 **Bug reports / feature requests**: use [GitHub Issues](https://github.com/hk20013106/Phylo3D-Trait/issues). Pull requests are welcome; see [`CONTRIBUTING.md`](CONTRIBUTING.md).

---

## 1. Key Features & Architectural Innovations

- 🚀 **Dual Rendering Engines**:
  - **Fixed Four-Layer WebGL2 Depth Peeling (`--renderer four-layer`)** *(Recommended)*: Per-fragment Order-Independent Transparency (OIT) with zero external JavaScript dependencies (< 1 MB standalone HTML).
  - **Classic Plotly Backend (`--renderer plotly`)**: Familiar Plotly.js 3D scene engine with extensive camera and layout controls.
- 💎 **True Order-Independent Transparency (OIT)**:
  - Bounded fragment depth peeling peels the nearest 4 curtain layers per pixel.
  - Omission transmittance error is mathematically bounded ($\le 0.81\%$ at opacity 0.70; $\le 6.25\%$ at opacity 0.50; $\le 0.16\%$ at opacity 0.80).
  - **Zero trace-sorting artifacts**: Completely eliminates WebGL painter's algorithm sorting glitches, popping, and trace-clipping during 360° orbits.
- 📐 **Adaptive Front-Facing Scientific Axes (No Box Frame)**:
  - **Clean open aesthetic**: Obstructive 5-line 3D bounding box frames have been completely eliminated.
  - **Dynamic front-corner tracking (`frontAxisCorner`)**: Numerical axes for **Trait value ($Y$)** and **Time before present ($Z$, Ma)** automatically anchor to the viewer-facing front corner across all azimuth (`yaw`) and elevation (`pitch`) angles.
  - **Outward ticks & titles (`outward2D`)**: Axis ticks and labels always project outward into empty screen space, never penetrating or obscuring the phylogenetic tree.
- 🏷️ **Camera-Aware Species Label Anchoring**:
  - Species labels dynamically detect the camera azimuth hemisphere (`eyeX`).
  - Automatically flips alignment between positive and negative $X$ hemispheres (`translate(3px, -50%)` vs `translate(calc(-100% - 3px), -50%)`), guaranteeing taxon names project outward from tips without invading tree branches.
- 🔍 **Interactive Node Picking & Ancestral Diagnostics**:
  - **Terminal Tips**: Hover reveals Taxon name, Node ID, Trait value ($Y$), Evolutionary Time ($Z = 0$), and Tree Layout position ($X$).
  - **Ancestral Internal Nodes**: Hover reveals Clade hash ID, Ancestral Trait value ($Y$), Divergence Age ($Z$, Ma), Layout position ($X$), and descendant taxon summary.
  - **Visual Guidance**: High-contrast orange marker dot and dynamic vertical dashed projection line connecting nodes to the trait baseline.
- 💾 **Publication-Grade Export Toolbar**:
  - **Reset**: Instantly restore default camera preset (`yaw`, `pitch`, `zoom`).
  - **PNG Export**: 2× Retina resolution raster export capturing curtains, centerlines, axes, labels, and colorbar into a crisp publication-ready image.
  - **Hybrid SVG Export**: Native SVG packaging the WebGL 4-layer depth-peeled curtain raster inside an `<image>` element, with all axes, tick marks, titles, species labels, and colorbar exported as lossless, editable vector graphics (`<line>`, `<text>`, `<rect>`).
- 🔒 **Deterministic Clade Identity**:
  - Stable IDs for ancestral nodes are derived only from their descendant tip names, so child-order changes such as `(A,B)` vs `(B,A)` do not change node identity.
  - Algorithm: trim names → deduplicate → lexicographically sort → join with a literal comma → SHA-256 (UTF-8) → keep the first 12 lowercase hex characters → prefix `clade:`.
  - Exact rule: `clade_id = "clade:" + sha256(",".join(sorted(set(descendant_tips))).encode("utf-8")).hexdigest()[:12]`.
  - Users should normally **not calculate these IDs manually**; run `template-values` to generate every internal-node ID together with its descendant-tip list.

### Order-Independent Transparency (OIT): Opaque vs 0.2 Transparency

<p align="center">
  <img src="docs/assets/preview_transparency_comparison.png" alt="Opaque vs 0.2 Transparency Comparison" width="100%">
</p>

- **Left (Standard Opaque, `--opacity 1.0`)**: Foreground curtain walls completely occlude internal ancestral nodes, deeper clades, and branching topology.
- **Right (Four-Layer OIT, `--opacity 0.8`, 20% transparency)**: Fragment-level depth peeling renders deep-time ancestral lineages, intermediate clades, and trait shifts clearly visible through semi-transparent curtains without any trace-sorting artifacts or popping across 360° orbits.

---

## 2. Rendering Engines Comparison

| Feature / Capability | Four-Layer WebGL2 (`--renderer four-layer`) | Classic Plotly (`--renderer plotly`) |
| :--- | :--- | :--- |
| **Primary Use Case** | **Publication figures, transparency, clean presentation** | Standard exploration, legacy workflows |
| **Transparency Method** | **Fragment-level Depth Peeling (4 layers OIT)** | Primitive-level Painter's Algorithm |
| **Transparency Quality** | **Glitch-free across 360° orbits, no popping** | Trace sorting / camera sorting required |
| **HTML Bundle Size** | **Ultra-lightweight (< 1 MB self-contained)** | Heavier (~3.5 MB with Plotly.js CDN/bundle) |
| **JS Dependencies** | **Zero external libraries (pure native WebGL2 + SVG)** | Requires Plotly.js runtime |
| **Scientific Axes** | **Adaptive Front-Corner tracking (Y & Z only, No Box Frame)** | Full 3D Cartesian Bounding Box |
| **Interactive Hover** | **Tips + Internal Nodes (descendants & vertical guide line)** | Tips only (Scatter3d markers) |
| **Outward Label Flip** | **Native dynamic camera-aware flip** | Plotly textposition anchor |
| **Toolbar & Export** | **Built-in Reset, 2× PNG, and Hybrid Vector/Raster SVG** | Plotly standard modebar snapshot |

---

## 3. Scientific Coordinate System

The 3D space is mapped to an orthogonal rectangular phylogram:

| Axis | Scientific Meaning | Description |
|---|---|---|
| **$X$** | **Tree Layout** | Horizontal lineage separation ($0, 1, \dots, N-1$ at terminal tips; internal nodes positioned at children centroids). |
| **$Y$** | **Trait Value ("Height")** | Trait value directly determines vertical elevation in 3D space. Low trait $\rightarrow$ low $Y$; high trait $\rightarrow$ high $Y$. |
| **$Z$** | **Evolutionary Time** | Divergence age / time before present. Tips at $Z = 0$, internal nodes at $Z > 0$, root at $Z = \text{root\_age}$ (Ma). |

$$\text{Point}_k = (X_k, \text{Trait}_k, \text{Time}_k)$$

### Coupling of Height and Color
- **Top branch geometry** strictly obeys $Y = \text{Trait}$, and branch top lines are colored by the local trait value.
- **Curtain Mode `branch` (`--curtain-color-mode branch`)**: Vertically projects the local top branch trait color down each panel to the baseline. This removes artificial vertical gradients while preserving continuous evolutionary trait transitions along the branches.
- **Curtain Mode `height` (`--curtain-color-mode height`, default)**: Preserves the historical vertical gradient where `vertex color intensity == vertex Y`.
- **Independent Color Reversal (`--reverse-colorscale`)**: Reverses only the color palette lookup table without inverting trait heights or modifying scientific values.

> [!IMPORTANT]
> **No Built-in Ancestral State Reconstruction**:
> **Phylo3D-Trait is a visualization engine; it does not perform ASR.** All tip and ancestral node trait values must be reconstructed beforehand (e.g. via `phytools::fastAnc()`, `ape::ace()`, Brownian Motion, or OU models) and supplied in the input CSV/TSV table.

---

## 4. Quickstart: Beauty Portfolio

Clone the repository, install the stable package, and render the presentation-focused portfolio dataset:

```bash
git clone https://github.com/hk20013106/Phylo3D-Trait.git
cd Phylo3D-Trait
pip install phylo3d-trait

phylo3d-trait plot \
  --tree examples/beauty_portfolio/tree.nwk \
  --values examples/beauty_portfolio/node_values.csv \
  --output beauty_portfolio.html \
  --renderer four-layer \
  --baseline-y 0 \
  --opacity 0.8 \
  --curtain-color-mode branch \
  --centerline-color trait
```

Open `beauty_portfolio.html` in a modern browser.

For the complete start-to-finish workflow and six visual parameter demonstrations, see the **[Tutorial](https://hk20013106.github.io/Phylo3D-Trait/tutorial.html)**.

---

### Perspective projection

Orthographic projection remains the default. To make distant branches visually
converge, append these options to your existing plotting command:

```bash
--renderer four-layer --projection perspective --perspective-strength 20 --centerline-color "#000000"
```

The WebGL2 HTML includes a Perspective slider (0 = orthographic, 100 = strongest
perspective), with Reset restoring the original view. Changing projection preserves
scientific coordinates and trait colors; PNG/SVG export uses the active view.
The percentage is a Phylo3D-Trait camera-distance scale, not a calibrated SigmaPlot
setting. Plotly accepts `--projection perspective` but not `--perspective-strength`.

### Interactive tree width and trait height

The Four-Layer HTML provides independent **Tree width (X)** and **Trait height (Y)**
sliders. Drag them at any camera angle to adjust the proportions before exporting
PNG or SVG. Both default to 1× and normally span 0.25–4×; the range also includes
the initial CLI value if it lies outside that span. Scroll to zoom out if a wide
or tall tree exceeds the viewport. Reset restores both initial scales and the camera.

To reproduce a preferred initial shape in either renderer, set:

```bash
--tree-axis-scale 1.8 --trait-axis-scale 0.7
```

These are independent visual axis multipliers. Scientific trait values,
divergence times, colors, and topology remain unchanged. Plotly supports the
CLI/API scales; the live width and height sliders are Four-Layer controls.

### Fixed trait axis and color scale

For comparison across datasets, specify a shared **raw** trait interval in either renderer:

```bash
--trait-range 4.5 13.0
```

This fixes both the trait height axis (Y) and color scale, and places the curtain
baseline at the lower bound. Values outside the interval are rejected rather
than clipped. Raw trait values and divergence times remain unchanged. The option
works with `--trait-display-offset`, but not the dataset-relative
`--trait-display-range`. Omitting it preserves the automatic range.

Four-Layer PNG/SVG exports automatically fit the complete tree, visible axes,
species labels and colorbar, even if the current browser view is cropped.
The export retains the current orientation, perspective and axis proportions,
and restores the original interactive zoom after capture.

---

## 5. Examples

### Beauty Portfolio: presentation controls
- **Tree**: [`examples/beauty_portfolio/tree.nwk`](examples/beauty_portfolio/tree.nwk)
- **Complete node values**: [`examples/beauty_portfolio/node_values.csv`](examples/beauty_portfolio/node_values.csv)
- **Purpose**: synthetic presentation-only dataset used to compare axis transforms, opacity, and coloring modes with the same topology and values.
- **Visual gallery**: see the [Tutorial](https://hk20013106.github.io/Phylo3D-Trait/tutorial.html#7-visual-portfolio-six-ways-to-render-the-same-data).

### Eulipotyphla: real-data workflow
- **Starting tree**: [`examples/eulipotyphla/tree_eulipotyphla.nwk`](examples/eulipotyphla/tree_eulipotyphla.nwk) — 38-tip dated ultrametric tree.
- **Observed tip traits**: [`examples/eulipotyphla/tip_traits.csv`](examples/eulipotyphla/tip_traits.csv).
- **Workflow/provenance**: [`examples/eulipotyphla/README.md`](examples/eulipotyphla/README.md).
- Generate the 37 internal/root stable IDs with `template-values`, then supply independently reconstructed ancestral trait values.

---

## 6. Installation & Testing

Install the stable release from PyPI:

```bash
pip install phylo3d-trait
phylo3d-trait --help
```

For development from source:

```bash
git clone https://github.com/hk20013106/Phylo3D-Trait.git
cd Phylo3D-Trait
pip install -e ".[dev]"
pytest tests/ -v
```

---

## 7. Citation, Support & Contributing

If you use **Phylo3D-Trait** in research, cite the software using [`CITATION.cff`](CITATION.cff). The Zenodo repository DOI is [10.5281/zenodo.23044881](https://doi.org/10.5281/zenodo.23044881).

Current software citation:

> He, K. (2026). *Phylo3D-Trait: Deep-Time Macroevolutionary 3D Trait Visualization*, version 0.3.2. GitHub: https://github.com/hk20013106/Phylo3D-Trait. Zenodo: https://doi.org/10.5281/zenodo.23044881

The motivating macroevolutionary application concerns hemoglobin buffering power ($\beta\text{Hb4}$) and respiratory adaptation across deep-time mammal and bird phylogenies.

### Contributing

Bug reports, reproducible rendering problems, feature requests, documentation improvements, and pull requests are welcome. Please use the GitHub issue templates and include the smallest reproducible tree/value files when reporting a visualization or parsing bug. See [`CONTRIBUTING.md`](CONTRIBUTING.md) before submitting code.

### Project scope

Phylo3D-Trait is a visualization engine. It does not perform phylogenetic inference, tree dating, sequence analysis, statistical model fitting, or ancestral-state reconstruction.
