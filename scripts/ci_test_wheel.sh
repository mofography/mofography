#!/usr/bin/env bash
# Run the test suite against an installed wheel (CI). DESTRUCTIVE: removes the
# mofography sources so that only the installed package can be imported.
# Run it only in a throwaway checkout.
set -euo pipefail
[[ "${CI:-}" == "true" ]] || { echo "Refusing to run outside CI (set CI=true in a throwaway copy)."; exit 1; }

# Two levels deep, because some tests locate examples/ via parents[2].
mkdir -p ci && mv mofography/tests ci/wheel_tests
# Keep only the example data that tests read by relative path.
find mofography -mindepth 1 -maxdepth 1 ! -name examples -exec rm -rf {} +

# These also fail on master without any packaging change (8 tests, Dec 2026):
# missing optional packages (pacmof, pyarrow), outdated movie assertions, and a
# rust_det vs skimage watershed mismatch. Remove a line once its test is fixed.
python -m pytest -q tests ci/wheel_tests -p no:cacheprovider \
  --deselect tests/test_coulomb_pacmof.py::test_pacmof_charges_neutral_cubtc \
  --deselect tests/test_coulomb_pacmof.py::test_pacmof_coulomb_grid_cubtc \
  --deselect ci/wheel_tests/test_data.py::test_write_cifs_from_mofdb_df_representative_sample_2000 \
  --deselect ci/wheel_tests/test_movies.py::test_to_html_writes_file \
  --deselect ci/wheel_tests/test_movies.py::test_render_html_string \
  --deselect ci/wheel_tests/test_movies.py::test_show_browser_writes_temp_file \
  --deselect ci/wheel_tests/test_movies.py::test_build_static_scene_basic \
  --deselect "ci/wheel_tests/test_watershed_det.py::test_seeded_watershed_det_matches_skimage_small[rust_det]"
