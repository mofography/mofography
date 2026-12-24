# Changelog

## 2026.12.25.1

### Default framework radii

Distance-grid backends and pocket typing now use Bondi radii with CRC fallback.
The Bondi, CRC and Alvarez columns are bundled from the mendeleev database.
An element with no radius in the selected table or CRC raises a `ValueError`
that names the element.

For Rust grids and default pocket typing, Cu changes from 1.70 to 1.96 Å,
Zn from 1.73 to 2.01 Å, Zr from 2.12 to 2.23 Å and Cd from 1.58 to 2.18 Å.
The Rust and typing defaults change for 49 elements in total: Li, Sc, Ti, V,
Cr, Mn, Fe, Co, Ni, Cu, Zn, Ga, Br, Y, Zr, Nb, Mo, Tc, Ru, Rh, Pd, Ag, Cd, Sn,
Te, La, Ce, Pr, Nd, Pm, Sm, Eu, Gd, Tb, Dy, Ho, Er, Tm, Yb, Lu, Hf, Ta, W, Re,
Os, Ir, Pt, Au, and Hg.

For the CPU grids that previously used CRC, H changes from 1.10 to 1.20 Å,
Li from 1.82 to 1.81 Å, and Br from 1.85 to 1.83 Å.

Use an explicit per-atom array to reproduce prior results. For an old CRC-based
CPU calculation, use `vdw_radii_angstrom(atoms, "crc")`. For an old Rust or
pocket-typing calculation, recover the exact framework radii from the
calculation's saved `seg["input_params"]["vdw_radii_by_symbol"]` when available,
or use the original helper from the historical source:

```sh
git show 5af916f:mofography/vdw_radii.py > old_vdw_radii.py
```

```python
import mofography as mgr
from old_vdw_radii import default_vdw_radii_angstrom as previous_radii

radii = previous_radii(atoms)  # One value per atom in the input order, in Å
dgrid = mgr.dgrid_from_atoms_rust(atoms, spacing=0.5, radii=radii)
# Pass the same array as typing_radii if reproducing historical pocket typing.
```

Pass `vdw_radii_angstrom=radii` to segmentation to record the exact inputs.
See [measured differences on the example CIFs](docs/vdw_radii_migration.md).
