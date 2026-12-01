# U14e: offline correlation audit

Source: `term_correlation.json`, SHA-256 `c8b0521bea477e9a359cdfcce6d688f47eea41ffa399bdcc111dac6911e54fa5`.
Run: `278737016461a2544d58d0069b7ca31c2aabb1ef7d2df06786f51d916fcb4fd8` (PySCF 2.13.1).
**Historical data only; no new CASSCF/NEVPT2 calculation.**

## Two comparisons with different meanings

All values in mEh relative to the same ROHF reference; `E2` below is the **term mean**; Δtotal = root-0 E_CAS + term-mean E2 (the archived convention).

| Δ (to − from) | ΔE_CAS | ΔE2 (term mean) | Δtotal |
|---|---:|---:|---:|
| ⁵L° CAS(6,13) − ⁵L° CAS(4,12) | -11.042 | +8.342 | -2.700 |
| ⁷M° − ⁵L°, both CAS(6,13) | -17.211 | +51.141 | +33.930 |

The first row changes the partition within **one term**; the second is a **term gap**. Neither ΔE_CAS is an intrinsic static-correlation energy.

## 7s probability bounds: an unusual but rigorous 1-RDM inference

For ⁵L° CAS(6,13), `n_7s = 1.823466` from the active density, projected onto the s channel; this is **not** a Löwdin or natural-orbital population analysis.
Let `p0`, `p1`, `p2` be probabilities of zero, one, two 7s electrons. Then `n_7s = p1 + 2 p2` and `p0+p1+p2=1`.
Thus **82.347% ≤ p2 ≤ 91.173%**, and **8.827% ≤ P(7s not doubly occupied) ≤ 17.653%**.
A 2-RDM or CI-determinant occupancy mask is required to determine `p2` exactly; do not infer a 7s→6d promotion probability from the mean occupation alone.
For the spin-pure ⁷M° (S=3, six active electrons), double occupation is forbidden in a maximal-spin state: `p2 = 0`, `p1 ≈ 0.999547`.

## Eight external NEVPT2 classes, **root 0 only**

Convention: **ΔE_class = E_class(⁵L°) − E_class(⁷M°)**. Unlike the term-gap row above, this is in the opposite direction and uses root 0. The sign is stated explicitly to avoid ambiguity.

| Class | Group | E2(⁵L°) | E2(⁷M°) | ΔE2 | norm ⁵L° | norm ⁷M° |
|---|---|---:|---:|---:|---:|---:|
| `Sr` | no inactive hole | -15.924 | -2.187 | -13.737 | 0.01621 | 0.00254 |
| `Si` | with inactive hole | -20.910 | -13.106 | -7.804 | 0.03038 | 0.02051 |
| `Sijrs` | with inactive hole | -53.064 | -53.853 | +0.789 | 0.35886 | 0.36199 |
| `Sijr` | with inactive hole | -58.310 | -55.329 | -2.981 | 0.23618 | 0.22440 |
| `Srsi` | with inactive hole | -61.846 | -61.726 | -0.120 | 0.33888 | 0.33887 |
| `Srs` | no inactive hole | -21.945 | -15.499 | -6.445 | 0.06562 | 0.05728 |
| `Sij` | with inactive hole | -38.585 | -32.679 | -5.906 | 0.12422 | 0.10663 |
| `Sir` | with inactive hole | -63.825 | -48.876 | -14.949 | 0.14856 | 0.12155 |

**Ranked signed class contributions** (bar length ∝ |ΔE2|; `−` stabilizes ⁵L°):

| Class | Signed ΔE2 | Relative magnitude |
|---|---:|---|
| `Sir` | -14.949 | −███████████████ |
| `Sr` | -13.737 | −██████████████ |
| `Si` | -7.804 | −████████ |
| `Srs` | -6.445 | −██████ |
| `Sij` | -5.906 | −██████ |
| `Sijr` | -2.981 | −███ |
| `Sijrs` | +0.789 | +█ |
| `Srsi` | -0.120 | −█ |

Root-0 class difference: **-51.153 mEh**; term-mean difference: **-51.141 mEh**. They should not be silently conflated.

| Perturber-space group | ΔE2(⁵L°−⁷M°), root 0 | Fraction of signed total |
|---|---:|---:|
| with inactive hole | -30.971 mEh | 60.5% |
| no inactive hole | -20.182 mEh | 39.5% |

These are *perturber-space* classes, **not** shell-specific or uniquely static/dynamic energies.

## What explains large class differences? A diagnostic identity

Set `N = reported class norm`, `R = E2_class/N`. The **exact algebraic identity** is
`ΔE = (N_5−N_7)(R_5+R_7)/2 + (R_5−R_7)(N_5+N_7)/2`.
It describes where a class difference is concentrated in the *reported norm* versus *energy-per-norm*. It is **not** a physical decomposition into matrix-element and denominator effects. For strongly contracted NEVPT2, do not interpret `R` as a specific orbital excitation denominator without checking PySCF definitions.

| Class | ΔE from norm term | ΔE from ratio term |
|---|---:|---:|
| `Sr` | -12.607 | -1.130 |
| `Si` | -6.547 | -1.257 |
| `Sijrs` | +0.464 | +0.325 |
| `Sijr` | -2.905 | -0.076 |
| `Srsi` | -0.002 | -0.117 |
| `Srs` | -2.524 | -3.921 |
| `Sij` | -5.427 | -0.479 |
| `Sir` | -11.233 | -3.716 |

The norm term supplies the larger part of the class difference in `Sr`, `Si`, `Sijrs`, `Sijr`, `Sij`, `Sir`; the ratio term in `Srsi`, `Srs`. This is a **priority for deeper analysis**, not proof of a 7s-specific causal channel.

## Next measurements (do not estimate from this JSON)

1. Read the stored, root-specific CI arrays + active MO column mapping and compute `p0,p1,p2`, configuration-sector weights and consistency with `n_7s`; this source JSON lacks the needed CI amplitudes.
2. At one fixed CAS(6,13) orbital basis and the same LS term, compare the CI space with the 7s **forced doubly occupied** against the unrestricted six-electron CAS. Keep the two CI Hamiltonians and physical spin/term constraints consistent.
3. Inspect the contributions to `Sr`, `Sir`, `Si`, `Srs` by available angular/radial excitation blocks and PySCF's contraction; clearly label any decomposition of internally contracted vectors as representation-dependent.
4. Do **not** start a large CAS(6,N) ladder yet: validate the above cheaper checks first.
