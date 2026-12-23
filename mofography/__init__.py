"""A powerful python package for the analysis, visualization, featurization and machine learning on molecular pores in nanoporous materials."""

# Before anything that loads the compiled backend
from ._cpu_check import check_cpu

check_cpu()
del check_cpu

# Add imports here
from .compute import *
from .analyze import *
from .visualize import *
from .helper import *
from .data import *
from .workflow import *
from .raspa_helper import *
from .rust_fun import *
from .winding_percolation import *
from .movies import *
from .threejs_viz import (
    Figure3D,
    Figure3js,
    Figure3JS,
    MovieFigure,
    add_trace as add_trace_3js,
    add_traces as add_traces_3js,
    plot_surface_dgrid_3js,
    plot_cell_3js,
    draw_framework_3js,
    plot_framework_as_mesh_3js,
    plot_maxima_3js,
    plot_maxima_from_grid_3js,
    plot_connections_3js,
    plot_connections_as_it_is_3js,
    plot_windows_3js,
    plot_windows_from_results_3js,
    plot_percolated_cluster_meshes_3js,
    plot_percolation_windows_3js,
)

from importlib.metadata import PackageNotFoundError, version as _pkg_version

try:
    __version__ = _pkg_version("mofography")
except PackageNotFoundError:  # running from a source tree that was never installed
    __version__ = "unknown"
del _pkg_version, PackageNotFoundError
