# U14e -- the term-resolved correlation read

Generated 2026-12-01T03:06:52 by `scripts/u14e/u14e_correlation.py` (pyscf 2.13.1; m-tied windows, tie = True; input fingerprint, stored as `run_hash` `278737016461a254`).  mEh against the ROHF rung / eV.  `E_CAS` is a certified state's energy (root 0); `E2` the strongly contracted NEVPT2 correction with the window as solved (root 0, and the term mean over the components with its spread); neither is a static or a dynamic correlation energy.  The readouts are kept apart: a total is quoted per convention -- root 0 against root 0, or the term mean of the per-root totals.  † the archived convention: root-0 E_CAS plus the term-mean E2 -- these records predate the per-root totals.  Every class sum reproduces the kernel within 4e-08 mEh; PySCF's prelude would re-partition nothing on these states (resorted 0 everywhere).  The records: `term_correlation.json`.

**The states at their own optima**

| state | term | E_CAS | E2 (spread) | total, root 0 | total, term mean | s / p / d / f electrons | closure | purity (var L², S²) | parity | residual | level | other-spin roots below |
|---|---|---:|---|---:|---:|---|---:|---|---|---:|---:|---|
| `5Lo@4-12m` | 5L° of 5f³6d7s² (odd; the ground term) | -41.894 / -1.1400 | -342.740 / -9.3264 (0.051) | -384.646 / -10.4667 | -384.634 / -10.4664 † | 0.00 / 0.00 / 1.00 / 3.00 | 3.8e-13 | 5.9e-06, 3.6e-14 | -1.0000 | 2.5e-06 | — | 0, — |
| `5Lo@6-13` | 5L° of 5f³6d7s² (odd; the ground term) | -52.936 / -1.4405 | -334.398 / -9.0994 (0.039) | -387.345 / -10.5402 | -387.334 / -10.5399 † | 1.82 / 0.00 / 1.18 / 3.00 | 3.8e-13 | 1.5e-06, 6.4e-11 | -1.0000 | 5.8e-06 | — | 19, 13.588 / +0.3698 |
| `7Mo@6-13` | 7M° of 5f³6d²7s (odd) | -70.147 / -1.9088 | -283.257 / -7.7078 (0.018) | -353.402 / -9.6166 | -353.404 / -9.6166 † | 1.00 / 0.00 / 2.00 / 3.00 | 3.7e-13 | —, — | -1.0000 | 3.7e-06 | — | — |
| `5Le@6-13` | 5L of 5f²6d²7s² (even) | -11.944 / -0.3250 | -327.671 / -8.9164 (0.140) | -339.617 / -9.2415 | -339.615 / -9.2414 † | 1.93 / 0.00 / 2.07 / 2.00 | 3.7e-13 | —, — | +1.0000 | 1.9e-05 | — | — |

**The matched comparisons (`to` minus `from`; each readout convention its own row)**

| from | to | same term | readout | ΔE_CAS | ΔE2 | Δtotal |
|---|---|---|---|---:|---:|---:|
| `5Lo@4-12m` | `5Lo@6-13` | yes | root0 | -11.042 / -0.3005 | +8.343 / +0.2270 | -2.699 / -0.0734 |
| `5Lo@4-12m` | `5Lo@6-13` | yes | legacy † | -11.042 / -0.3005 | +8.342 / +0.2270 | -2.700 / -0.0735 |
| `7Mo@6-13` | `5Lo@6-13` | no (a term gap) | root0 | +17.211 / +0.4683 | -51.153 / -1.3919 | -33.942 / -0.9236 |
| `7Mo@6-13` | `5Lo@6-13` | no (a term gap) | legacy † | +17.211 / +0.4683 | -51.141 / -1.3916 | -33.930 / -0.9233 |
| `5Lo@6-13` | `5Le@6-13` | no (a term gap) | root0 | +40.992 / +1.1154 | +6.736 / +0.1833 | +47.727 / +1.2987 |
| `5Lo@6-13` | `5Le@6-13` | no (a term gap) | legacy † | +40.992 / +1.1154 | +6.728 / +0.1831 | +47.719 / +1.2985 |

The archived comparisons passed the guard as it was (one reference, basis, ECP, route and tie; both converged); their records predate the term gate.

**The eight Koopmans classes of root 0 (mEh; the norm in brackets) -- a partition of the PERTURBER SPACE, not of a physical correlation energy**

| state | Sr | Si | Sijrs | Sijr | Srsi | Srs | Sij | Sir | sum | with inactive hole | without |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `5Lo@4-12m` |   -2.201 (0.0040) |  -24.973 (0.0338) |  -75.853 (0.3989) |  -84.194 (0.2916) |  -55.273 (0.3021) |   -6.226 (0.0331) |  -46.372 (0.1464) |  -47.659 (0.1097) | -342.752 | -334.325 |   -8.427 |
| `5Lo@6-13` |  -15.924 (0.0162) |  -20.910 (0.0304) |  -53.064 (0.3589) |  -58.310 (0.2362) |  -61.846 (0.3389) |  -21.945 (0.0656) |  -38.585 (0.1242) |  -63.825 (0.1486) | -334.409 | -296.540 |  -37.869 |
| `7Mo@6-13` |   -2.187 (0.0025) |  -13.106 (0.0205) |  -53.853 (0.3620) |  -55.329 (0.2244) |  -61.726 (0.3389) |  -15.499 (0.0573) |  -32.679 (0.1066) |  -48.876 (0.1215) | -283.256 | -265.569 |  -17.687 |
| `5Le@6-13` |  -14.940 (0.0139) |  -24.263 (0.0357) |  -46.124 (0.3293) |  -51.853 (0.2261) |  -51.443 (0.2829) |  -26.700 (0.0645) |  -40.332 (0.1365) |  -72.019 (0.1784) | -327.673 | -286.034 |  -41.639 |
| `5Lo@6-13/5Lo L1` |  -11.641 (0.0141) |  -22.222 (0.0334) |  -53.177 (0.3589) |  -55.585 (0.2258) |  -61.616 (0.3417) |  -19.694 (0.0790) |  -34.403 (0.1122) |  -57.717 (0.1411) | -316.055 | -284.719 |  -31.336 |
| `5Lo@6-13/7Mo` |   -5.194 (0.0059) |  -13.221 (0.0209) |  -53.191 (0.3589) |  -55.161 (0.2246) |  -61.274 (0.3420) |  -15.303 (0.0582) |  -33.068 (0.1082) |  -52.493 (0.1300) | -288.904 | -268.407 |  -20.497 |
| `5Lo@6-13/5Ko` |  -17.546 (0.0169) |  -25.489 (0.0363) |  -53.056 (0.3589) |  -58.537 (0.2370) |  -61.936 (0.3387) |  -22.427 (0.0646) |  -38.964 (0.1252) |  -67.811 (0.1576) | -345.766 | -305.793 |  -39.973 |

**The levels of `5Lo@6-13` (the parent's own window), root 0 frozen where it lies against the parent's root 0**

| level | E_CAS | E2 | total |
|---|---:|---:|---:|
| `5Lo@6-13/5Lo L1` | +41.175 / +1.1204 | +18.354 / +0.4994 | +59.529 / +1.6199 |
| `5Lo@6-13/7Mo` | -13.588 / -0.3698 | +45.505 / +1.2382 | +31.916 / +0.8685 |
| `5Lo@6-13/5Ko` | +10.937 / +0.2976 | -11.357 / -0.3090 | -0.420 / -0.0114 |

7M° minus 5L° in the root-0 totals, both frozen in one window: `5Lo@6-13` +31.90 / +0.868; `5Le@6-13` +38.47 / +1.047; `7Mo@6-13` +29.11 / +0.792.
