"""Regression test: derivative channels of the 8-channel tricubic LJ grid (mgr_rust.egrid_tricubic_from_atoms).

Channels: [E, dE/ds_x, dE/ds_y, dE/ds_z, d2E/ds_x ds_y, d2E/ds_x ds_z, d2E/ds_y ds_z, d3E/ds_x ds_y ds_z], each derivative multiplied by
extent/(N-1) per differentiated axis (s = fractional coordinate; cell = column vectors, r = cell @ s).  The three mixed second derivatives
contract the Cartesian Hessian as H_f = J^T H_r J with J_ab = cell[a, b]; a previous version used wrong coefficients for the xz/yz terms
(egrid_tricubic_common.rs), which is detected here in orthogonal AND triclinic cells.
"""
import itertools
import numpy as np
import pytest
from ase.geometry import cellpar_to_cell

mgr_rust = pytest.importorskip("mgr_rust")
EPS, SIG, N, CUT = 120.0, 3.2, 11, 7.0
SH = np.array(list(itertools.product((-1, 0, 1), repeat=3)), float)


def _energy(f, cell, atom_f):
    """Direct LJ energy of a probe at fractional f due to one atom (+ periodic images), truncated at CUT (no shift), as in the Rust kernel."""
    d = (f - atom_f)[None, :] + SH; r = np.linalg.norm(d @ cell.T, axis=1); r = r[r <= CUT]
    q = (SIG / r) ** 6; return float((4 * EPS * (q * q - q)).sum())


def _fd1(fun, f, axes, h):
    tot = 0.0
    for signs in itertools.product((1, -1), repeat=len(axes)):
        ff = f.copy()
        for a, s in zip(axes, signs): ff[a] += s * h
        tot += np.prod(signs) * fun(ff)
    return tot / (2 * h) ** len(axes)


def _fd(fun, f, axes, h):
    """central finite difference of the mixed derivative along the listed fractional axes, Richardson-extrapolated (removes the h^2 term)"""
    return (4 * _fd1(fun, f, axes, h / 2) - _fd1(fun, f, axes, h)) / 3


@pytest.mark.parametrize("par", [(16.0, 17.0, 18.0, 90, 90, 90), (16.0, 17.0, 18.0, 70, 80, 60)], ids=["orthogonal", "triclinic"])
def test_derivative_channels_match_analytic_lj(par):
    cell = cellpar_to_cell(par).T.copy(); atom = np.array([[0.02, -0.03, 0.01]])
    out = np.asarray(mgr_rust.egrid_tricubic_from_atoms(atom, cell, np.array([EPS]), np.array([SIG]), N, N, N, CUT, extent_x=1.0, extent_y=1.0, extent_z=1.0))
    g = out.reshape(8, N, N, N); scale = 1.0 / (N - 1)
    fun = lambda f: _energy(f, cell, atom[0])
    rng = np.random.default_rng(0); checked = 0
    for idx in itertools.product(range(N), repeat=3):
        if rng.random() > 0.25: continue
        f = -0.5 + np.array(idx) / (N - 1)
        E = fun(f)
        d = (f - atom[0])[None, :] + SH; rmin = np.linalg.norm(d @ cell.T, axis=1).min()
        if not (3.4 < rmin < 5.0): continue                    # smooth region: away from the repulsive core and from the sharp cutoff
        assert g[0][idx] == pytest.approx(E, rel=1e-9, abs=1e-9)
        want = [_fd(fun, f, (0,), 1e-3), _fd(fun, f, (1,), 1e-3), _fd(fun, f, (2,), 1e-3),
                _fd(fun, f, (0, 1), 2e-3), _fd(fun, f, (0, 2), 2e-3), _fd(fun, f, (1, 2), 2e-3), _fd(fun, f, (0, 1, 2), 4e-3)]
        sc = [scale, scale, scale, scale ** 2, scale ** 2, scale ** 2, scale ** 3]
        for c, (w, s) in enumerate(zip(want, sc), start=1):
            got = g[c][idx]; ref = w * s
            assert got == pytest.approx(ref, rel=2e-3, abs=1e-5 * s), (par, idx, c, got, ref)
        checked += 1
    assert checked > 15
