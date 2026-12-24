# Default radii comparison

The Cd radius for REHHOD returns from 1.58 to 2.18 Å (CRC fallback). Commit
[`71faa9a`](https://github.com/mofography/mofography/commit/71faa9a)
introduced the smaller Cd value alongside changes to the winding algorithm, and
reported a PLD change from 4.30 to 7.20 Å. In this radii-only comparison the PLD
rounds to 7.121 Å both ways. The repository's Core2000 comparison records a
Zeo++ PLD of 7.304 Å and LCD of 9.490 Å. The radii come directly from the
bundled source columns. [Core2000 comparison CSV](https://github.com/mofography/mofography/blob/2000bbe/core2000_window_fp_accessible_comparison.csv)

## Before and after

“Before” uses the default Rust radii at `5af916f`. “After” uses Bondi with
CRC fallback. Both use the same CIF, Rust distance grid at 0.5 Å spacing,
deterministic watershed (`mask_thickness=0.05`, `h=0.2`,
`min_distance=1.5`, `threshold_abs=1.5`), and winding percolation. Accessible
surface area uses marching cubes. Accessible void volume uses voxel counting.
Both use a 1.2 Å probe radius. The mesh backend skipped invalid per-region
submeshes in some structures. The surface areas are the values returned by
that backend.

The paired `COD_2100028`, `Case2-combined-revised` and `zif-4` runs used
`threshold_abs=0.05` to identify their narrow cavities. The first two have
maximum clearance below the probe radius, so their accessible area and volume
are zero. For `marksid-018`, the fixture lacks a CIF data-block header. Its
explicit P1 fractional coordinates and cell were read as written and evaluated
using the Rust R-tree grid at 1.0 Å spacing for the 55,286-atom cell. The two
defaults both give 1.70 Å for every atom in this carbon-only fixture.

| CIF | LCD (Å) | PLD (Å) | Accessible area (m²/g) | Accessible void volume (cm³/g) |
|---|---:|---:|---:|---:|
| `REHHOD_clean` | 9.091 → 9.091 | 7.121 → 7.121 | 1959.3 → 1946.7 | 0.3548 → 0.3429 |
| `ABAVIJ_clean` | 4.218 → 4.218 | 2.178 → 2.178 | 0.0 → 0.0 | 0.0000 → 0.0000 |
| `ADARAA_clean` | 12.263 → 12.303 | 4.986 → 4.986 | 2571.4 → 2572.5 | 0.3682 → 0.3643 |
| `COD_2100028` | 1.740 → 1.740 | 1.072 → 1.072 | 0.0 → 0.0 | 0.0000 → 0.0000 |
| `Case2` | 3.467 → 3.467 | 2.598 → 2.598 | 524.3 → 524.3 | 0.0223 → 0.0223 |
| `Case2-combined-revised` | 1.261 → 1.261 | 0.000 → 0.000 | 0.0 → 0.0 | 0.0000 → 0.0000 |
| `DUT-75_experimental_kaskel` | 17.732 → 17.732 | 5.232 → 5.232 | 4068.1 → 4068.1 | 1.3160 → 1.3160 |
| `DUT-75_uncapped` | 21.810 → 21.290 | 6.405 → 6.405 | 3979.6 → 3996.3 | 1.4561 → 1.4498 |
| `FOTNIN_clean` | 33.333 → 33.333 | 29.628 → 29.628 | 2820.5 → 2835.0 | 3.3915 → 3.3835 |
| `LTA` | 9.461 → 9.461 | 3.081 → 3.081 | 1020.1 → 1020.1 | 0.1211 → 0.1211 |
| `LTA-96` | 10.556 → 10.556 | 3.488 → 3.488 | 1168.3 → 1168.3 | 0.1529 → 0.1529 |
| `LTA96` | 10.556 → 10.556 | 3.488 → 3.488 | 1168.3 → 1168.3 | 0.1529 → 0.1529 |
| `MIL-47-P1-RASPA` | 7.447 → 7.447 | 6.878 → 6.878 | 1619.1 → 1618.7 | 0.2511 → 0.2511 |
| `MIL-47-RASPA` | 7.447 → 7.447 | 6.878 → 6.878 | 1619.1 → 1618.7 | 0.2511 → 0.2511 |
| `NU-1000` | 29.415 → 29.415 | 28.815 → 28.815 | 2983.3 → 2980.7 | 1.3032 → 1.3030 |
| `NU-1000_S1` | 29.415 → 29.415 | 28.815 → 28.815 | 2983.3 → 2980.7 | 1.3032 → 1.3030 |
| `P1-Cu-BTC` | 12.597 → 12.077 | 6.548 → 6.548 | 2421.8 → 2448.2 | 0.4716 → 0.4611 |
| `P1-IRMOF-1` | 15.076 → 15.076 | 7.914 → 7.914 | 3253.4 → 3226.5 | 0.9271 → 0.9265 |
| `TOVKOG_clean` | 22.609 → 22.609 | 12.913 → 12.913 | 4016.5 → 4014.2 | 2.0345 → 2.0323 |
| `UiO-66-RASPA` | 7.804 → 7.804 | 3.346 → 3.346 | 1666.2 → 1660.7 | 0.1472 → 0.1467 |
| `VIGNOQ_clean` | 8.328 → 8.328 | 2.803 → 2.803 | 1186.3 → 1118.7 | 0.1372 → 0.1292 |
| `VUSKEA_clean` | 14.993 → 14.993 | 7.631 → 7.631 | 3081.0 → 3051.9 | 0.8909 → 0.8889 |
| `WUPNIF_clean` | 3.630 → 3.630 | 2.894 → 2.894 | 381.0 → 381.0 | 0.0162 → 0.0162 |
| `ZIF-69-RASPA` | 7.733 → 7.733 | 5.546 → 5.546 | 1351.1 → 1351.1 | 0.1478 → 0.1478 |
| `ZIF-8-RASPA` | 11.391 → 11.391 | 3.007 → 3.007 | 1818.9 → 1818.9 | 0.2842 → 0.2842 |
| `Zn4O_cluster_with_hydrogen` | 9.015 → 8.980 | 5.911 → 5.911 | 2373.7 → 2334.7 | 0.4160 → 0.4141 |
| `c6ce00407e_c6ce00407e4` | 53.857 → 53.857 | 27.790 → 27.790 | 6502.5 → 6491.7 | 14.4312 → 14.4305 |
| `hypotheticalMOF_1003830_0_0_4_10_10_0` | 8.530 → 8.530 | 4.249 → 4.249 | 1924.4 → 1918.9 | 0.2054 → 0.2054 |
| `hypotheticalMOF_15286_i_0_j_17_k_17_m_0` | 14.825 → 14.825 | 10.317 → 10.317 | 3977.4 → 3955.0 | 1.6502 → 1.6497 |
| `hypotheticalMOF_1_i_0_j_0_k_0_m_0_cat_1` | 4.407 → 4.326 | 2.636 → 2.636 | 1358.9 → 1331.2 | 0.0606 → 0.0594 |
| `hypotheticalMOF_2000756_0_0_2_32_32_0` | 26.824 → 26.304 | 14.722 → 14.722 | 4428.2 → 4445.3 | 2.7208 → 2.7151 |
| `hypotheticalMOF_22242_0_0_1_0_9_0` | 5.940 → 5.940 | 5.451 → 5.451 | 1309.0 → 1307.9 | 0.1544 → 0.1544 |
| `hypotheticalMOF_27262_1_0_2_9_9_0` | 7.882 → 7.882 | 5.601 → 5.601 | 2473.7 → 2473.7 | 0.3314 → 0.3314 |
| `hypotheticalMOF_5026325_3_0_0_27_27_0` | 23.599 → 23.599 | 16.507 → 16.507 | 4557.9 → 4542.5 | 3.7026 → 3.7021 |
| `hypotheticalMOF_5071180_i_2_j_25_k_1_m_0` | 14.535 → 14.535 | 9.607 → 9.607 | 3811.5 → 3811.5 | 1.2828 → 1.2828 |
| `hypotheticalMOF_7002752_0_0_4_28_28_0` | 18.420 → 18.420 | 11.489 → 11.489 | 3870.3 → 3868.5 | 2.0903 → 2.0902 |
| `ic101935f_si_002_tobacco` | 13.311 → 13.311 | 8.463 → 8.463 | 4335.7 → 4320.9 | 1.4862 → 1.4854 |
| `intentionally_messed_up_hmof1` | 4.407 → 4.326 | 2.636 → 2.636 | 1394.6 → 1365.7 | 0.0620 → 0.0607 |
| `ja_512311a_si_007_tobacco` | 11.692 → 11.692 | 10.060 → 10.060 | 3622.7 → 3610.0 | 1.1269 → 1.1264 |
| `marksid-018` | 21.440 → 21.440 | 5.723 → 5.723 | 1492.9 → 1492.9 | 0.3196 → 0.3196 |
| `nbob_sym_5_mc_2_sym_5_on_13_L_16` | 21.257 → 20.823 | 15.104 → 15.104 | 5408.8 → 5424.3 | 3.4295 → 3.4249 |
| `nu1000_2` | 28.891 → 28.891 | 28.320 → 28.320 | 2920.3 → 2919.9 | 1.2724 → 1.2724 |
| `super_csq_sym_5_mc_2_sym_8_mc_9_L_12` | 30.220 → 30.220 | 26.839 → 26.839 | 2604.1 → 2604.1 | 1.1287 → 1.1287 |
| `super_hMOF_22242` | 6.019 → 6.019 | 5.460 → 5.460 | 1315.0 → 1313.9 | 0.1531 → 0.1529 |
| `super_nu1000` | 29.414 → 29.414 | 28.815 → 28.815 | 3013.9 → 3011.7 | 1.2996 → 1.2995 |
| `zif-4` | 2.580 → 2.580 | 1.316 → 1.326 | 0.0 → 0.0 | 0.0000 → 0.0000 |

RULXOM, IVEKEA and LAJLEP were listed in the historical Core2000 comparison,
but no CIFs by those names were found under `~/repos`.

## Verification

- All 118 rows in each source table match mendeleev 1.4.0, including missing
  entries. The package adds no runtime dependency. The web app's Bondi lookup
  agrees for all 103 elements with a finite radius. For atomic numbers 104–118
  it has no finite result and the package raises a named error.
- Existing suite before the change had 106 passes, 8 failures, and 2 skips.
  After the change it had 245 passes, the same 8 failures, and the same 2
  skips. The 139 added cases pass. Existing expected values and tolerances
  were kept. The pre-existing failures cover missing PACMOF and Parquet support,
  movie assertions and the deterministic watershed comparison with scikit-image.
- The tests exercise the CPU and Rust distance-grid entry points, including lazy
  variants and compatibility aliases. The CuPy/CUDA backend was unavailable on
  the Mac.
- Caller-provided arrays still override the defaults. The TraPPE example in
  `property_calculation.qmd`, covalent radii in older IZA and LTA examples,
  visualization radii, and explicitly defined probe radii retain their own inputs.
