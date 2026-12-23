"""Calculate periodic pocket geometry and prepare Blender input for a CIF."""

import argparse
from itertools import product
import json
from pathlib import Path

from ase import Atoms
from ase.io import read
import numpy as np

import mofography as mgr
from mofography.analyze import compute_aromatic_cycles, unwrap_aromatic_cycle_positions
from mofography.movies import (
    DEFAULT_STYLES,
    compute_surface_mesh,
    make_aromatic_rings_trace,
    make_framework_instanced_trace,
)

STYLES = ("ball_and_stick", "stick", "space_filling")


def pocket_meshes(dgrid, regions, atoms, shift, probe_radius):
    # Replace the periodic endpoint planes after rolling. Marching cubes samples
    # the real clearance at the cell faces, leaving intersecting pores open.
    interior = (slice(None, -1),) * 3

    def shifted_periodic(grid):
        return np.pad(np.roll(grid[interior], shift, axis=(0, 1, 2)), ((0, 1),) * 3, mode="wrap")

    clearance = shifted_periodic(dgrid)
    if not clearance.min() < probe_radius < clearance.max():
        return {}
    surface = compute_surface_mesh(atoms, clearance, shifted_periodic(regions), isovalue=probe_radius)
    vertices = np.asarray(surface["positions"]).reshape(-1, 3) - atoms.cell.array.sum(axis=0) / 2
    faces = np.asarray(surface["indices"], dtype=int).reshape(-1, 3)
    # Give each entire triangle one pocket label so patches meet along shared edges.
    first, second, third = np.asarray(surface["labels"], dtype=int)[faces].T
    face_labels = np.where(second == third, second, first)
    meshes = {}
    for label in np.unique(face_labels):
        selected = faces[face_labels == label, ::-1]
        indices, local_faces = np.unique(selected, return_inverse=True)
        meshes[int(label)] = {"vertices": vertices[indices].tolist(), "faces": local_faces.reshape(-1, 3).tolist()}
    return meshes


def periodic_framework(atoms, offset, show_rings):
    cell = atoms.cell.array
    inverse_cell = np.linalg.inv(cell)
    fractional = atoms.get_scaled_positions()

    def bonded_at_origin(extra):
        shifted = atoms.copy()
        # Wrap to the displayed cell, then subtract its Cartesian center as for the pore mesh.
        shifted.positions = ((fractional + offset + extra) % 1 - 0.5) @ cell
        return mgr.update_with_covalent_bonds(shifted)

    positions, numbers, sites = [], [], {}

    def site_index(position, number):
        key = (int(number), *np.round(position, 5))
        if key not in sites:
            sites[key] = len(positions)
            positions.append(position.tolist())
            numbers.append(int(number))
        return sites[key]

    bonded = bonded_at_origin(np.zeros(3))
    indices = [site_index(xyz, number) for xyz, number in zip(bonded.positions, bonded.numbers)]
    bonds = {tuple(sorted((indices[a], indices[b]))) for a, b in bonded.info["covalent_bonds"]
             if indices[a] != indices[b]}
    rings = {}
    if show_rings:
        # Search several cell cuts. Rings missed at one boundary can be wholly
        # inside another cut. Deduplicate after translating back to the display cell.
        for extra in map(np.asarray, product((0.0, 0.25), repeat=3)):
            shifted = bonded_at_origin(extra) if extra.any() else bonded
            for ring in compute_aromatic_cycles(shifted):
                polygon = unwrap_aromatic_cycle_positions(ring, shifted.positions, cell)
                polygon -= extra @ cell
                center = polygon.mean(axis=0)
                polygon -= np.floor(center @ inverse_cell + 0.5) @ cell
                key = tuple(sorted(map(tuple, np.round(polygon, 5))))
                if key in rings:
                    continue
                # Order the projected sites around the ring to get perimeter edges.
                _, _, axes = np.linalg.svd(polygon - polygon.mean(axis=0), full_matrices=False)
                projected = (polygon - polygon.mean(axis=0)) @ axes[:2].T
                order = np.argsort(np.arctan2(projected[:, 1], projected[:, 0]))
                polygon = polygon[order]
                ring_numbers = shifted.numbers[np.asarray(ring)[order]]
                ids = [site_index(xyz, n) for xyz, n in zip(polygon, ring_numbers)]
                bonds.update(tuple(sorted(pair)) for pair in zip(ids, ids[1:] + ids[:1]))
                rings[key] = polygon

    display_atoms = Atoms(numbers=numbers, positions=positions, cell=cell)
    framework = {}
    for style in STYLES:
        traces = make_framework_instanced_trace(display_atoms, bonds=sorted(bonds), representation=style)
        framework[style] = {name: trace["data"] for name, trace in traces.items()}
    return framework, list(rings.values())


def ring_mesh_data(polygons):
    if not polygons:
        return None
    vertices, faces, cycles = [], [], []
    for polygon in polygons:
        start, size = len(vertices), len(polygon)
        vertices.extend(polygon.tolist())
        vertices.append(polygon.mean(axis=0).tolist())
        cycles.append(list(range(start, start + size)))
        faces.extend([start + size, start + i, start + (i + 1) % size] for i in range(size))
    ring_atoms = Atoms("C" * len(vertices), positions=vertices)
    outlines = make_aromatic_rings_trace(ring_atoms, cycles=cycles, use_instanced=True)["circles"]["data"]
    return {"outlines": outlines, "vertices": vertices, "faces": faces}


def pore_graph_data(segmentation, cell, shape, shift, spacing, minimum_window_radius):
    # Match the same centered, grid-shifted cell used for the surfaces. A shared
    # image translation keeps edges and their windows together across the cell cut.
    maxima = np.asarray(segmentation.get("all_maxima_conn", segmentation["all_maxima"]))
    if not maxima.size:
        return {"segments": [], "maxima": [], "windows": []}
    inverse_cell = np.linalg.inv(cell)
    # Allow maxima up to one grid step from a cell face, including skewed cells.
    margin = spacing * np.linalg.norm(inverse_cell, axis=0)
    offset = shift / shape - 0.5
    maxima_indices = np.rint(maxima).astype(int) % shape
    pocket_labels = segmentation["regions_pbc"][tuple(maxima_indices.T)]
    edges = {}
    nodes = {}
    windows = {}

    def in_display_cell(points):
        return np.all(np.abs(points) <= 0.5 + margin)

    for edge in segmentation["connections"]:
        labels, connected, _, positions, radii = edge[:5]
        if not connected or positions is None or radii is None:
            continue
        if any(label < 1 or label > len(maxima) for label in labels):
            continue
        indices = np.asarray(labels) - 1
        first_label, last_label = pocket_labels[indices]
        if not first_label or not last_label or first_label == last_label:
            continue
        key = tuple(sorted((int(first_label), int(last_label))))
        endpoints = maxima[indices] / shape + offset
        image = np.floor(endpoints.mean(axis=0) + 0.5)
        endpoints -= image
        if not in_display_cell(endpoints):
            continue
        pair = endpoints @ cell
        for position, radius in zip(positions, radii):
            window = np.asarray(position) @ inverse_cell + offset - image
            if not np.isfinite(radius) or radius < minimum_window_radius or not in_display_cell(window):
                continue
            if key not in edges or radius > edges[key][0]:
                edges[key] = (radius, pair, (window @ cell).tolist())

    lines = []
    for _, pair, window in edges.values():
        first, last = pair.tolist()
        for point in (first, last):
            nodes[tuple(np.round(point, 5))] = point
        windows[tuple(np.round(window, 5))] = window
        lines.extend(((first, window), (window, last)))
    styles = {key: DEFAULT_STYLES[key] for key in ("internal_nodes", "internal_windows", "internal_connections")}
    return {"segments": lines, "maxima": list(nodes.values()), "windows": list(windows.values()), "styles": styles}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cif", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--spacing", type=float, default=0.25, help="Distance-grid spacing in Å")
    parser.add_argument("--probe-radius", type=float, default=1.2, help="Pocket clearance cutoff in Å")
    parser.add_argument("--cell-origin", choices=("cif", "shifted"), default="shifted",
                        help="Use the CIF cell faces or shift the display cut by about a quarter cell")
    parser.add_argument("--no-rings", action="store_true", help="Omit aromatic circles and highlights")
    parser.add_argument("--pore-graph", action="store_true", help="Prepare nearby pore-graph nodes, edges and windows")
    parser.add_argument("--graph-window-radius", type=float,
                        help="Minimum window radius for graph edges in Å (defaults to the probe radius)")
    args = parser.parse_args()
    if args.spacing <= 0 or args.probe_radius < 0:
        parser.error("spacing must be positive and probe radius must be nonnegative")

    minimum_window_radius = args.probe_radius if args.graph_window_radius is None else args.graph_window_radius
    if not np.isfinite(minimum_window_radius) or minimum_window_radius < 0:
        parser.error("graph window radius must be finite and nonnegative")

    atoms = read(args.cif)
    dgrid = mgr.dgrid_from_atoms_rust(atoms, spacing=args.spacing).astype(np.float32)
    segmentation = mgr.do_periodic_segmentation_rust(
        dgrid, atoms, spacing=args.spacing, mask_thickness=0.05, h=0.2,
        min_distance=1.5, threshold_abs=1.5, minimum_window_separation=1.5,
        wall_thickness=0.05, extra_padding=5, compute_connections=args.pore_graph,
        watershed_backend="rust_det", disable_tqdm=True,
    )
    cell = atoms.cell.array
    shape = np.array(dgrid.shape) - 1
    shift = shape // 4 if args.cell_origin == "shifted" else np.zeros_like(shape)
    meshes = pocket_meshes(dgrid, segmentation["regions_pbc"], atoms, shift, args.probe_radius)
    framework, polygons = periodic_framework(atoms, shift / shape, not args.no_rings)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    data = {
        "pockets": meshes, "framework": framework, "rings": ring_mesh_data(polygons),
        "probe_radius": args.probe_radius, "cell_lengths": atoms.cell.lengths().tolist(),
        "cell": cell.tolist(),
    }
    if args.pore_graph:
        data["pore_graph"] = pore_graph_data(segmentation, cell, shape, shift, args.spacing, minimum_window_radius)
        print(f'Pore graph: {len(data["pore_graph"]["maxima"])} maxima and {len(data["pore_graph"]["windows"])} windows')
    args.output.write_text(json.dumps(data))
    print(f"{args.cif.stem}: grid {dgrid.shape}, {len(meshes)} pocket meshes, {len(polygons)} aromatic rings")


if __name__ == "__main__":
    main()
