"""Every distance-grid path must use the same default radii (Bondi/CRC with Mendeleev fill)."""
import numpy as np

import mofography as mgr
from mofography.cif_io import read_cif_to_ase
from mofography.vdw_radii import default_vdw_radii_angstrom


def _atoms():
    # Cu and H differ between the Bondi/CRC, old inline and covalent tables.
    return read_cif_to_ase("mofography/examples/TestCIFs/P1-Cu-BTC.cif")


def test_defaults_match_explicit_radii():
    atoms = _atoms()
    radii = default_vdw_radii_angstrom(atoms)
    for fn in (mgr.dgrid_from_atoms_rust, mgr.dgrid_from_atoms_cpu, mgr.dgrid_from_atoms_cpu_hybrid):
        default = np.asarray(fn(atoms, spacing=1.0))
        explicit = np.asarray(fn(atoms, spacing=1.0, radii=radii))
        np.testing.assert_allclose(default, explicit, err_msg=fn.__name__)


def test_segmentation_records_radii_only_when_told():
    atoms = _atoms()
    dgrid = mgr.dgrid_from_atoms_rust(atoms, spacing=0.5).astype(np.float32)
    kwargs = dict(spacing=0.5, disable_tqdm=True)

    silent = mgr.do_periodic_segmentation_rust(dgrid, atoms, **kwargs)["input_params"]
    assert silent["vdw_radii_set"] == "not_recorded"
    assert silent["vdw_radii_by_symbol"] is None

    told = mgr.do_periodic_segmentation_rust(dgrid, atoms, vdw_radii_set="bondi_crc_fallback", **kwargs)["input_params"]
    assert told["vdw_radii_by_symbol"] == {"H": 1.2, "C": 1.7, "O": 1.52, "Cu": 1.96}


def test_other_entry_points_use_default_radii():
    atoms = _atoms()
    radii = default_vdw_radii_angstrom(atoms)
    np.testing.assert_allclose(
        np.asarray(mgr.dgrid_from_atoms(atoms, spacing=1.0)),
        np.asarray(mgr.dgrid_from_atoms(atoms, spacing=1.0, radii=radii)),
    )
    path = np.array([[0, 0, 0], [3, 4, 5], [7, 7, 7]])
    np.testing.assert_allclose(
        mgr.get_distances_for_path(path, (10, 10, 10), atoms),
        mgr.get_distances_for_path(path, (10, 10, 10), atoms, radii=radii),
    )
