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


def test_segmentation_records_default_radii():
    atoms = _atoms()
    dgrid = mgr.dgrid_from_atoms_rust(atoms, spacing=0.5).astype(np.float32)
    out = mgr.do_periodic_segmentation_rust(dgrid, atoms, spacing=0.5, disable_tqdm=True)
    assert out["input_params"]["vdw_radii_set"] == "bondi_crc_fallback"
    assert out["input_params"]["vdw_radii_by_symbol"] == {"H": 1.2, "C": 1.7, "O": 1.52, "Cu": 1.7}
