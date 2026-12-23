<div align="center">

<img src="./docs/mofography_logo_dark_background.png#gh-dark-mode-only" alt="mofography" width="420" />
<img src="./docs/mofography_logo_white_background.png#gh-light-mode-only" alt="mofography" width="420" />

<img src="docs/feature_strip.svg" alt="Segmentation · Textural Properties · Pore Windows · Percolated Clusters · Pore Graphs · 3D Visualization · High-Throughput · ML Featurization" width="880" />

*Characterization toolkit for MOFs, zeolites, polymers, and other periodic nanoporous materials*

[![License](https://img.shields.io/badge/License-BSD--3--Clause-blue?logo=opensourceinitiative&logoColor=white)](LICENSE)
[![Release](https://img.shields.io/badge/Release-2026.10.09.1-success?logo=github&logoColor=white)](docs/releases-and-citing.md)
[![Python](https://img.shields.io/badge/Python-3.10%E2%80%933.12-3776ab?logo=python&logoColor=white)](#install)
[![Rust](https://img.shields.io/badge/Backend-Rust-dea584?logo=rust&logoColor=black)](docs/rust_backend_documentation.md)
[![Cite this code](https://img.shields.io/badge/Cite-this_code-2563eb?logo=zenodo&logoColor=white)](docs/releases-and-citing.md)
[![Web demo](https://img.shields.io/badge/Try-Web_demo-ff6b35?logo=huggingface&logoColor=white)](https://arung-northwestern-mofography-web-demo.hf.space/)
[![Documentation](https://img.shields.io/badge/Documentation-read_the_docs-0ea5e9?logo=quarto&logoColor=white&style=for-the-badge)](https://mofography.github.io/mofography/)

**[Documentation: tutorials, function reference, install guide](https://mofography.github.io/mofography/)**

[Features](#features) ·
[Who is it for?](#who) ·
[Install](#install) ·
[Quick test](#quick-test) ·
[Tutorials](#tutorials) ·
[Cite](#cite)

<img src="docs/mofography_overview.gif" alt="mofography workflow: framework, pore segmentation, pore graph, unfolded views" width="100%" />

</div>

**mofography** segments the void space of periodic nanoporous materials into pockets and builds **pore graphs** from them. One segmentation gives you global and pocket-level textural properties, pore types, windows, and percolation, plus interactive 3D views and graph descriptors for screening and machine learning (see [Features](#features)).

Core numerics run in a **Rust** backend (`mgr_rust`) behind a **Python** API.

> **Canonical code:** [mofography/mofography](https://github.com/mofography/mofography) · **Latest release:** [`2026.10.09.1`](https://github.com/mofography/mofography/releases/tag/2026.10.09.1) · branch `master`

---

<a id="features"></a>

## Features

Everything below is available from the Python module. Global properties and pocket-level properties come from the same segmentation, so you can go from a material-level number down to the individual pore that produced it.

| Capability | What you get | Learn more |
|---|---|---|
| **Pore diameters** | Largest cavity diameter (LCD), pore limiting diameter (PLD), and largest included sphere (LIS) along percolating pathways | [Compute pore diameters](https://mofography.github.io/mofography/compute_pore_diameters.html), [PLD and percolation](https://mofography.github.io/mofography/pld_and_percolation.html) |
| **Surface area and void volume** | Total (probe-center occupiable) and accessible (probe-center accessible) values, globally and per pocket | [Surface area](https://mofography.github.io/mofography/surface_area.html), [Accessibility](https://mofography.github.io/mofography/accessibility.html) |
| **Pore size distributions** | Global distributions, and pocket-wise distributions that do not undersample small pockets | [Pore size distributions](https://mofography.github.io/mofography/pore_size_distributions.html) |
| **Pocket segmentation** | The void space split into convex pockets with periodic boundary conditions handled | [Region segmentation](https://mofography.github.io/mofography/region_segmentation.html), [PBC considerations](https://mofography.github.io/mofography/pbc_considerations.html) |
| **Pocket types** | Fingerprinting of pockets by their local environment, to group chemically and geometrically similar pores | [Pocket type detection](https://mofography.github.io/mofography/pockets_detection.html) |
| **Pore windows** | Detection of the windows that connect pockets, including across periodic boundaries | [Connections and windows](https://mofography.github.io/mofography/connections_and_windows.html), [Window fingerprinting](https://mofography.github.io/mofography/window_fingerprinting.html) |
| **Pore graphs** | Pockets as nodes and windows as edges, annotated with local properties, as input for analysis and graph learning | [Region adjacency graph](https://mofography.github.io/mofography/region_adjacency_graph.html), [Graph neural network model on pore graphs (PoroNet)](https://mofography.github.io/mofography/PoroNet.html) |
| **Percolation** | Percolation thresholds for a given probe, and 3D plots of the accessible, percolating clusters of pockets | [PLD and percolation](https://mofography.github.io/mofography/pld_and_percolation.html) |
| **Visualization** | Interactive 3D views of the framework, pore surfaces, pockets, and pore graphs | [Visualization](https://mofography.github.io/mofography/framework_visualization_example.html) |
| **High throughput** | Parallel characterization of whole databases with a Rust core | [High-throughput characterization](https://mofography.github.io/mofography/hts_using_mofography.html) |

Not a Python user? The same core is available as a **CLI** ([`mgr_cli_py`](https://github.com/arung-northwestern/mgr_cli_py)) for terminal users and AI agents, and as a **web app** for anyone who prefers a GUI and does not code or use a terminal. Both expose a subset of the features above; see [Who should use what](#who).

Using an AI coding agent? Copy [`skills/mofography/SKILL.md`](skills/mofography/SKILL.md) into your agent's skills folder (for Claude Code, `.claude/skills/mofography/`) so it knows the Python API, the textural-property and percolation functions, and common pitfalls.

### Render mofography meshes in Blender (new)

Cu-BTC (HKUST-1) in ball-and-stick, stick, and van der Waals styles. [Blender rendering tutorial](https://mofography.github.io/mofography/blender_rendering.html).

<a href="https://mofography.github.io/mofography/blender_rendering.html"><img src="docs/images/tutorials/cu-btc-blender-ball-and-stick.webp" alt="Cu-BTC in ball-and-stick style" width="32%"/><img src="docs/images/tutorials/cu-btc-blender-stick.webp" alt="Cu-BTC in stick style" width="32%"/><img src="docs/images/tutorials/cu-btc-blender-space-filling.webp" alt="Cu-BTC in space-filling style" width="32%"/></a>

---

<a id="who"></a>

## Who should use what?

Pick your path by **role**. Three tools, one shared science core:

- **① Library** — this repo (`mofography` org)
- **② CLI + Streamlit** — [`mgr_cli_py`](https://github.com/arung-northwestern/mgr_cli_py) (personal repo)
- **③ Web demo** — [Hugging Face Space](https://arung-northwestern-mofography-web-demo.hf.space/) (hosted)

```mermaid
%%{init: {'themeVariables': {'fontSize': '20px', 'fontFamily': 'Helvetica, Arial, sans-serif'}, 'flowchart': {'htmlLabels': true, 'curve': 'basis', 'nodeSpacing': 28, 'rankSpacing': 40, 'padding': 10}}}%%
flowchart TB
  V("<b>Just curious?</b>")
  E("<b>A few MOFs?</b>")
  G("<b>Scripts / agents?</b>")
  R("<b>Research / ML?</b>")

  HF("<b>Web demo</b> ③<br/>No install · hosted")
  CLI("<b>CLI + app</b> ②<br/>Local · mgr_cli_py")
  LIB("<b>Library</b> ①<br/>Fastest · this repo")

  V --> HF
  E --> CLI
  G --> CLI
  R --> LIB

  classDef ask fill:transparent,stroke:#94a3b8,stroke-width:1.5px,stroke-dasharray:4 3
  classDef hf fill:#f9731614,stroke:#f97316,stroke-width:2.5px
  classDef cli fill:#14b8a614,stroke:#14b8a6,stroke-width:2.5px
  classDef lib fill:#8b5cf614,stroke:#8b5cf6,stroke-width:2.5px
  class V,E,G,R ask
  class HF hf
  class CLI cli
  class LIB lib
  linkStyle 0 stroke:#f97316,stroke-width:2px
  linkStyle 1,2 stroke:#14b8a6,stroke-width:2px
  linkStyle 3 stroke:#8b5cf6,stroke-width:2px
```

| | **① Library** (this repo) | **② CLI + web app** (`mgr_cli_py`) | **③ Web demo** (HF) |
|---|---|---|---|
| **Best for** | Papers, notebooks, HTS, custom analysis | A few structures, interactive UI, automation without a full env | Try before you install |
| **Install** | `pip install mofography` ([options](#install)) | Separate repo; `pip install -e .` + Rust ([README](https://github.com/arung-northwestern/mgr_cli_py)) | None — [open demo](https://arung-northwestern-mofography-web-demo.hf.space/) |
| **Performance** | **Fastest** on your hardware (`--release`, tuned to your CPU) | Fast locally; extra caching vs library | Shared **queue**, **~2 vCPUs** — often slower than local; **16 GB RAM** helps large cells |
| **Maintainer** | [`mofography`](https://github.com/mofography/mofography) org | Personal repo [`arung-northwestern/mgr_cli_py`](https://github.com/arung-northwestern/mgr_cli_py) (will go public; PRs via maintainer) | Hosted demo only |
| **AI / agents** | `import mofography` in code | **`mgrcli`** subprocess — no notebook context | Not for batch/agent pipelines |

> **Tip:** For serious work on medium/large cells, prefer **①** or **②** on your machine. Use **③** to explore the UI and export HTML; expect queueing at busy times.

**Self-hosted web app:** clone [`mgr_cli_py`](https://github.com/arung-northwestern/mgr_cli_py), install, then run Streamlit interactive mode (see that repo's README). It is **not** the same package as `pip install mofography` from this tree.

---

<a id="cite"></a>

## Cite this code

- **Software:** release tag **`2026.10.09.1`** + commit hash — [docs/releases-and-citing.md](docs/releases-and-citing.md), [CITATION.cff](CITATION.cff).
- **Main methods paper:** A. Gopalan*, C. Zheng, B. Azadpour, K. Shi*, L. Sarkisov, "Advanced High-Throughput Characterization of Nanoporous Materials using Pore Graphs". *ChemRxiv* 2026. [doi:10.26434/chemrxiv.15011793/v1](https://doi.org/10.26434/chemrxiv.15011793/v1)
- **Other relevant papers:**
  - **[Pore graph]**: C. Zheng, A. Gopalan, K. Shi*, "PoroNet: An Intrinsically Interpretable Pore Graph Neural Network for Resolving Pore-Level Adsorption in Metal–Organic Frameworks". *J. Chem. Theory Comput.* 2026, 22 (11), 5716–5730. [link](https://doi.org/10.1021/acs.jctc.6c00100)
  - **[Software benchmark]**: C. Zheng, A. Gopalan, K. Shi*, "Revisiting Percolation and Molecular Diffusion in Disordered Pore Networks". *Journal of Materials Chemistry A*, 2027. DOI: 10.1039/D6TA09314K. [link](https://doi.org/10.1039/D6TA09314K)


<details>
<summary>BibTeX</summary>

```bibtex
@article{gopalan2026mofography,
  title   = {Advanced High-Throughput Characterization of Nanoporous Materials using Pore Graphs},
  author  = {Gopalan, Arun and Zheng, Chao and Azadpour, Behnam and Shi, Kaihang and Sarkisov, Lev},
  journal = {ChemRxiv},
  year    = {2026},
  doi     = {10.26434/chemrxiv.15011793/v1},
  url     = {https://doi.org/10.26434/chemrxiv.15011793/v1}
}

@article{zheng2026poronet,
  title   = {{PoroNet}: An Intrinsically Interpretable Pore Graph Neural Network for Resolving Pore-Level Adsorption in Metal--Organic Frameworks},
  author  = {Zheng, Chao and Gopalan, Arun and Shi, Kaihang},
  journal = {Journal of Chemical Theory and Computation},
  year    = {2026},
  volume  = {22},
  number  = {11},
  pages   = {5716--5730},
  doi     = {10.1021/acs.jctc.6c00100}
}

@article{zheng2026percolation,
  title   = {Revisiting Percolation and Molecular Diffusion in Disordered Pore Networks},
  author  = {Zheng, Chao and Gopalan, Arun and Shi, Kaihang},
  journal = {Journal of Materials Chemistry A},
  year    = {2027},
  doi     = {10.1039/D6TA09314K},
  url     = {https://doi.org/10.1039/D6TA09314K}
}
```

</details>

```python
import mofography as m
print(m.__version__)
```

---

<a id="install"></a>

## Install the library

**Python:** 3.10–3.12 (3.11 recommended) · **OS:** Linux, macOS, Windows

| Option | Use it when | Needs Rust? | What happens under the hood |
|---|---|---|---|
| [**1. pip / uv**](#install-pypi) (recommended) | You want to use the library | No | Downloads a prebuilt wheel: the Python code plus `mgr_rust` already compiled for your OS and CPU family (x86-64 needs AVX2). Nothing is compiled. |
| [**2. Install script**](#install-script) | You want the source code and an editable install | Yes ([rustup](https://rustup.rs/)) | Clones the repository, installs dependencies, compiles `mgr_rust` (release) on your machine, then installs in editable mode. |
| [**3. Native build**](#install-native) | You want to tune for your exact CPU | Yes (fetched by the build if missing) | Downloads the source package and compiles `mgr_rust` with your CPU's instruction set. |
| [**4. Manual**](#install-manual) | You are developing, or manage your own conda env | Yes | The steps of option 2, run by hand. |

> **Which CPU is each option built for?**
> - **pip / uv, x86-64 Linux and Windows:** built for `x86-64-v3` (AVX2), which covers Intel Haswell (2013) or newer and AMD Ryzen/EPYC.
> - **pip / uv, Apple Silicon and ARM Linux:** generic build for the architecture.
> - **Install script and manual:** compiled on your machine, but for a *generic* CPU by default. On x86-64 that is slower than the pip wheel. Set `RUSTFLAGS="-C target-cpu=native"` first for full speed.
>
> **Intel Macs and older x86-64 CPUs without AVX2:** there is no matching prebuilt wheel (on an old CPU, `import mofography` says so). Build for your own machine with the install script:
>
> ```bash
> curl -fsSL https://raw.githubusercontent.com/mofography/mofography/master/scripts/install_mofography.sh | RUSTFLAGS="-C target-cpu=native" bash -s -- --mode uv-sandbox
> ```
>
> If you would like an Intel Mac wheel on PyPI, please [open an issue](https://github.com/mofography/mofography/issues). On Intel Macs the optional `sparse` package is not installed, so the legacy pure-Python segmentation functions that need it are unavailable.

> **Upgrading from a source install?** Remove the old packages first: `pip uninstall mgr_rust mofography`.

<a id="install-pypi"></a>

### 1. pip / uv (recommended)

```bash
pip install mofography
```

```bash
uv add mofography
```

<a id="install-script"></a>

### 2. Install script

Linux / macOS, in a fresh `.venv` created by [uv](https://github.com/astral-sh/uv):

```bash
curl -fsSL https://raw.githubusercontent.com/mofography/mofography/master/scripts/install_mofography.sh | bash -s -- --mode uv-sandbox
```

Linux / macOS, into the conda env or venv you already activated:

```bash
curl -fsSL https://raw.githubusercontent.com/mofography/mofography/master/scripts/install_mofography.sh | bash -s -- --mode pip-existing
```

Windows (PowerShell):

```powershell
git clone https://github.com/mofography/mofography.git; cd mofography; .\scripts\install_mofography.ps1
```

To pin a paper or release version, add `--ref`:

```bash
curl -fsSL https://raw.githubusercontent.com/mofography/mofography/master/scripts/install_mofography.sh | bash -s -- --mode uv-sandbox --ref 2026.10.09.1
```

<a id="install-native"></a>

### 3. Native build

```bash
RUSTFLAGS="-C target-cpu=native" pip install --no-cache-dir --no-binary mofography mofography
```

<a id="install-manual"></a>

### 4. Manual

```bash
conda create -n mgr_env python=3.11 -y && conda activate mgr_env
git clone https://github.com/mofography/mofography.git && cd mofography
pip install -e .
```

After `git pull`, run `pip install -e .` again to rebuild Rust.

**Verify:** `python -c "import mgr_rust, mofography as m; print(m.__version__)"`

More detail: [docs/rust_backend_documentation.md](docs/rust_backend_documentation.md), [install guide](https://mofography.github.io/mofography/install.html).


---

<a id="quick-test"></a>

## Quick test

```python
import numpy as np
import mofography as mgr
from mofography.cif_io import read_cif_to_ase

atoms = read_cif_to_ase("examples/TestCIFs/P1-IRMOF-1.cif")

# 1. Distance grid
spacing = 0.5  # Å
dgrid = mgr.dgrid_from_atoms_rust(atoms, spacing=spacing).astype(np.float32)

# 2. Periodic segmentation: pockets, PBC merging, windows
seg = mgr.do_periodic_segmentation_rust(
    dgrid, atoms, spacing=spacing,
    compute_connections=True, return_dgrid=True, disable_tqdm=True,
)

# 3. Pore graph (pockets = nodes, windows = edges)
rag = mgr.rag_from_connections(seg["connections"], seg["all_maxima"])
print(rag)
```

See the full [Quick start](https://mofography.github.io/mofography/quick_start.html) for pocket types, windows, and textural properties (LCD, PLD, surface area, void volume).

Interactive **Three.js HTML** is not stored in this repo; export from the **web demo** or [`mgr_cli_py`](https://github.com/arung-northwestern/mgr_cli_py), or regenerate with `examples/gen_*_threejs.py`.

---

<a id="tutorials"></a>

## Tutorials & documentation

**Read the docs: [mofography.github.io/mofography](https://mofography.github.io/mofography/)**. The site has the tutorials below, the [function reference](https://mofography.github.io/mofography/reference/), and the install guide. GitHub shows `.qmd` tutorials as plain text, so read those on the website; the `.ipynb` notebooks render fine on GitHub.

The list below mirrors the [Learn page](https://mofography.github.io/mofography/learn.html). To build the site locally, see [Building the docs](#building-the-docs).

### Basic tutorials (recommended order)

1. [Quick start](https://mofography.github.io/mofography/quick_start.html) ([source](docs/quick_start.qmd)) — CIF to pore graph, pocket types, windows, and textural properties **(new)**
2. [Guide to choosing functions](https://mofography.github.io/mofography/choosing_functions.html) ([source](docs/choosing_functions.qmd)) — which function to call for each task **(new)**
3. [Distance grid](https://mofography.github.io/mofography/distance_grid.html) ([source](docs/distance_grid.qmd))
4. [Region segmentation](https://mofography.github.io/mofography/region_segmentation.html) ([source](docs/region_segmentation.qmd))
5. [PBC considerations](https://mofography.github.io/mofography/pbc_considerations.html) ([source](docs/pbc_considerations.qmd))
6. [Connections and windows](https://mofography.github.io/mofography/connections_and_windows.html) ([source](docs/connections_and_windows.qmd))
7. [Pore graph (region adjacency graph, RAG)](https://mofography.github.io/mofography/region_adjacency_graph.html) ([source](docs/region_adjacency_graph.ipynb))
8. [Compute pore diameters](https://mofography.github.io/mofography/compute_pore_diameters.html) ([source](docs/compute_pore_diameters.ipynb))
9. [Surface area and void volume](https://mofography.github.io/mofography/surface_area.html) ([source](docs/surface_area.qmd))
10. [PLD and percolation (winding method)](https://mofography.github.io/mofography/pld_and_percolation.html) ([source](docs/pld_and_percolation.ipynb))
11. [Pore size distributions](https://mofography.github.io/mofography/pore_size_distributions.html) ([source](docs/pore_size_distributions.qmd))
12. [Pocket type detection](https://mofography.github.io/mofography/pockets_detection.html) ([source](docs/pockets_detection.qmd)) **(new)**
13. [Three.js plotting](https://mofography.github.io/mofography/threejs_plotting.html) ([source](docs/threejs_plotting.qmd)) **(new)**
14. [Basic structure visualization using Plotly](https://mofography.github.io/mofography/quick_structure_visualization.html) ([source](docs/quick_structure_visualization.ipynb))

### Advanced tutorials

- [MOFDB example](https://mofography.github.io/mofography/mofdb_example.html) ([source](docs/mofdb_example.ipynb))
- [High-throughput characterization](https://mofography.github.io/mofography/hts_using_mofography.html) ([source](docs/hts_using_mofography.ipynb))
- [Graph neural network model on pore graphs (PoroNet)](https://mofography.github.io/mofography/PoroNet.html) ([source](docs/PoroNet.qmd)) **(new)**
- [Advanced geometric and topological pore network properties](https://mofography.github.io/mofography/property_calculation.html) ([source](docs/property_calculation.qmd))
- [Structure analysis](https://mofography.github.io/mofography/basic_structure_io.html) ([source](docs/basic_structure_io.ipynb))
- [Aromatic ring detection](https://mofography.github.io/mofography/aromatic_ring_detection.html) ([source](docs/aromatic_ring_detection.qmd))
- [Functional group detection](https://mofography.github.io/mofography/detect_functional_groups_in_dataset.html) ([source](docs/detect_functional_groups_in_dataset.ipynb))
- [Advanced structure visualization](https://mofography.github.io/mofography/framework_visualization_example.html) ([source](docs/framework_visualization_example.ipynb))
- [Render pores and frameworks in Blender](https://mofography.github.io/mofography/blender_rendering.html) ([source](docs/blender_rendering.qmd)) **(new)**
- [Framework subset visualization](https://mofography.github.io/mofography/plot_subset_as_mesh_tutorial.html) ([source](docs/plot_subset_as_mesh_tutorial.ipynb))

**Deeper knowledge** (parameter tuning, distance-grid and watershed backends, accessibility methods, and more) is on the [Learn page of the docs](https://mofography.github.io/mofography/learn.html#deeper-knowledge); see the website for the full list.

Also: [install](https://mofography.github.io/mofography/install.html), [CLI quick start](https://mofography.github.io/mofography/cli_quickstart.html), [API reference](https://mofography.github.io/mofography/reference/).

---

## Building the docs

To build the website locally, or update the live GitHub Pages site (`gh-pages` branch, manual deploy), see [BUILDING_DOCS.md](BUILDING_DOCS.md).

---

## Releases & metadata

Calendar-version tags and collaborator citations: [docs/releases-and-citing.md](docs/releases-and-citing.md). Maintainer TODOs (Zenodo, `mgr_cli_py` links): [docs/PAPER_METADATA_TODO.md](docs/PAPER_METADATA_TODO.md).

---

## Acknowledgements

This material is based upon work supported by the ACS Petroleum Research Fund under Doctoral New Investigator Grant 68604-DNI6 and NSF CAREER Award No. 2543449.

---

## Copyright

Copyright © 2022–2026, Arun Gopalan and contributors. [BSD-3-Clause](LICENSE).

Scaffolding from the [MolSSI Python Cookiecutter](https://github.com/molssi/cookiecutter-cms).
