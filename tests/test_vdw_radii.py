"""Regression tests for bundled radii and distance-grid defaults."""

from functools import partial

from ase import Atoms
from ase.data import chemical_symbols
import numpy as np
import pytest

import mofography as mgr
from mofography.pocket_typing import resolve_typing_vdw_radii
from mofography.vdw_radii import (
    ALVAREZ_VDW_RADII_PM,
    BONDI_VDW_RADII_PM,
    CRC_VDW_RADII_PM,
    MENDELEEV_VDW_RADII_PM,
    default_vdw_radii_angstrom,
    typing_vdw_radii_angstrom,
    vdw_radii_angstrom,
    vdw_radii_input_metadata,
)


SYMBOLS = ["H", "C", "O", "Cu", "Zn", "Zr", "Cd"]
BONDI_WITH_CRC = [1.20, 1.70, 1.52, 1.96, 2.01, 2.23, 2.18]


@pytest.mark.parametrize(
    ("name", "table", "raw", "resolved"),
    [
        ("bondi", BONDI_VDW_RADII_PM,
         [120, 170, 152, np.nan, np.nan, np.nan, np.nan], BONDI_WITH_CRC),
        ("crc", CRC_VDW_RADII_PM,
         [110, 170, 152, 196, 201, 223, 218], [1.10, 1.70, 1.52, 1.96, 2.01, 2.23, 2.18]),
        ("alvarez", ALVAREZ_VDW_RADII_PM,
         [120, 177, 150, 238, 239, 252, 249], [1.20, 1.77, 1.50, 2.38, 2.39, 2.52, 2.49]),
    ],
)
def test_radii_values_and_sources(name, table, raw, resolved):
    atoms = Atoms(SYMBOLS)
    np.testing.assert_allclose(table.loc[SYMBOLS], raw, rtol=0, atol=1e-12)
    np.testing.assert_allclose(vdw_radii_angstrom(atoms, name), resolved, rtol=0, atol=1e-12)
    np.testing.assert_allclose(resolve_typing_vdw_radii(atoms, name), resolved, rtol=0, atol=1e-12)
    metadata = vdw_radii_input_metadata(atoms, radii_set=name)
    assert list(metadata["vdw_radii_by_symbol"].values()) == resolved
    assert MENDELEEV_VDW_RADII_PM is CRC_VDW_RADII_PM


@pytest.mark.parametrize(("alias", "name"), [
    ("bondi_crc_fallback", "bondi"),
    ("bondi1964", "bondi"),
    ("mendeleev", "crc"),
    ("webapp", "crc"),
    ("alv", "alvarez"),
])
def test_typing_aliases(alias, name):
    atoms = Atoms(SYMBOLS)
    np.testing.assert_array_equal(
        resolve_typing_vdw_radii(atoms, alias), vdw_radii_angstrom(atoms, name),
    )


def test_alvarez_crc_fallback():
    assert np.isnan(ALVAREZ_VDW_RADII_PM["Pm"])
    np.testing.assert_array_equal(vdw_radii_angstrom(Atoms("Pm"), "alvarez"), [2.38])


# Atomic-number order. Captured from mgr_cli_py mgr.vdw_radii, set "bondi".
# The web app has no finite value for the 15 elements marked None.
WEB_BONDI_PM = (
    120, 140, 181, 153, 192, 170, 155, 152, 147, 154,
    227, 173, 184, 210, 180, 180, 175, 188, 275, 231,
    215, 211, 207, 206, 205, 204, 200, 197, 196, 201,
    187, 211, 185, 190, 183, 202, 303, 249, 232, 223,
    218, 217, 216, 213, 210, 210, 211, 218, 193, 217,
    206, 206, 198, 216, 343, 268, 243, 242, 240, 239,
    238, 236, 235, 234, 233, 231, 230, 229, 227, 226,
    224, 223, 222, 218, 216, 216, 213, 213, 214, 223,
    196, 202, 207, 197, 202, 220, 348, 283, 247, 245,
    243, 241, 239, 243, 244, 245, 244, 245, 245, 245,
    246, 246, 246, None, None, None, None, None, None, None,
    None, None, None, None, None, None, None, None,
)


@pytest.mark.parametrize(("symbol", "pm"), list(zip(chemical_symbols[1:], WEB_BONDI_PM, strict=True)))
def test_default_matches_web_app_bondi(symbol, pm):
    atoms = Atoms([symbol])
    for resolve in (default_vdw_radii_angstrom, typing_vdw_radii_angstrom):
        if pm is None:
            with pytest.raises(ValueError, match=rf"\b{symbol}\b"):
                resolve(atoms)
        else:
            np.testing.assert_allclose(resolve(atoms), [pm / 100], rtol=0, atol=1e-12)


@pytest.mark.parametrize("grid_builder", [
    pytest.param(partial(mgr.dgrid_from_atoms, n_neighbors=6), id="dgrid_from_atoms"),
    pytest.param(partial(mgr.dgrid_from_atoms_cpu, n_neighbors=6), id="dgrid_from_atoms_cpu"),
    pytest.param(partial(mgr.dgrid_from_atoms_cpu, precompute=False, n_neighbors=6), id="cpu-lazy"),
    mgr.dgrid_from_atoms_cpu_no_aabb,
    pytest.param(partial(mgr.dgrid_from_atoms_cpu_hybrid, n_neighbors=6), id="dgrid_from_atoms_cpu_hybrid"),
    pytest.param(partial(mgr.dgrid_from_atoms_cpu_hybrid, precompute=False, n_neighbors=6), id="hybrid-lazy"),
    mgr.dgrid_from_atoms_rust,
    mgr.dgrid_from_atoms_exp_rust,
    mgr.dgrid_from_atoms_rtree_rust,
    mgr.dgrid_from_atoms_rtree_interp_rust,
    pytest.param(mgr.dgrid_from_atoms_aabb_rust, marks=pytest.mark.filterwarnings(
        "ignore:dgrid_from_atoms_aabb_rust is deprecated:DeprecationWarning")),
    pytest.param(mgr.dgrid_from_atoms_aabb_interp_rust, marks=pytest.mark.filterwarnings(
        "ignore:dgrid_from_atoms_aabb_interp_rust is deprecated:DeprecationWarning")),
])
def test_cpu_grids_default_to_bondi_with_crc(grid_builder):
    atoms = Atoms(
        SYMBOLS,
        positions=[[1, 1, 1], [4, 1, 1], [7, 1, 1], [1, 4, 1], [4, 4, 1], [7, 4, 1], [1, 7, 1]],
        cell=[9, 9, 9], pbc=True,
    )
    explicit = grid_builder(atoms, spacing=1.0, radii=np.array(BONDI_WITH_CRC))
    default = grid_builder(atoms, spacing=1.0, radii=None)
    np.testing.assert_array_equal(np.asarray(default), np.asarray(explicit))
