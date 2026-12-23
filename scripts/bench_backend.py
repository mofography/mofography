"""Time the main Rust kernels, to compare builds (baseline vs native etc.).

Usage: python scripts/bench_backend.py LABEL OUT.json
Run from the repository root with the build under test installed.
"""
import json
import sys
import time

import numpy as np

import mofography as mgr
from mofography.cif_io import read_cif_to_ase

CIFS = ["examples/TestCIFs/P1-IRMOF-1.cif", "examples/TestCIFs/DUT-75_uncapped.cif"]
REPEATS = 5


def best(fn):
    fn()  # warm-up
    times = []
    for _ in range(REPEATS):
        t = time.perf_counter()
        fn()
        times.append(time.perf_counter() - t)
    return min(times)


results = {}
for path in CIFS:
    atoms = read_cif_to_ase(path)
    name = path.rsplit("/", 1)[-1][:-4]
    spacing = 0.3
    dgrid = mgr.dgrid_from_atoms_rust(atoms, spacing=spacing).astype(np.float32)
    results[f"{name}: distance grid"] = best(lambda: mgr.dgrid_from_atoms_rust(atoms, spacing=spacing))
    results[f"{name}: segmentation"] = best(
        lambda: mgr.do_periodic_segmentation_rust(dgrid, atoms, spacing=spacing, disable_tqdm=True)
    )
    results[f"{name}: pore sizes"] = best(
        lambda: mgr.compute_pore_sizes_uniform_rust(dgrid, atoms, num_samples_total=5000)
    )

with open(sys.argv[2], "w") as handle:
    json.dump({"label": sys.argv[1], "seconds": results}, handle)
print(sys.argv[1], json.dumps(results, indent=1))
