# U14e correlation: interpretation and reproducible analysis protocol

> **Status in this repository (2026-12-01).** Received with the external review's second pass (see `REVIEW_AND_PLAN.md`, status banner): the methods note, a protocol and not a calculation. The term-resolved records follow its naming, and since the term gate every energy by its readout convention (root 0 / term mean: `scripts/u14e/u14e_correlation.py`).

This note defines how to interpret **already measured** active-space and
SC-NEVPT2 quantities. It is not a claim that a universal additive static /
dynamic correlation decomposition exists. For engineering instructions,
see [REVIEW_AND_PLAN.md](REVIEW_AND_PLAN.md); for reproducible numeric
evidence see the generated [CORRELATION_AUDIT.md](CORRELATION_AUDIT.md).

## 1. Distinguish the three mathematical questions

1. **A state identity problem:** do the CI eigenvectors actually form
   the correct \((L,S,\pi)\) multiplet? The CAS(6,13) free-SA example
   shows that 17 lowest roots may be a *fragment of* the \(^{7}M^o\)
   19-fold orbital multiplet, not the desired \(^{5}L^o\).
2. **A model-space problem:** does a chosen active space allow the
   configurations essential for a qualitatively correct wavefunction?
   CAS(4,12) leaves 7s² fully occupied in every CAS determinant;
   CAS(6,13) allows 7s holes and resolves another competing term.
3. **A perturbation problem:** how much of the remaining correlation is
   described externally by a chosen second-order treatment? This
   depends on the state, Dyall reference, orbital partition and
   treatment of near-empty active orbitals, not only on CAS size.

The energies are `E_CAS` and `E2_external`; **do not** label them
`E_static` and `E_dynamic`. The important directly comparable quantities
are the **same-term CAS change** and the **same-orbital-state term gap**,
with all signs and policies explicit.

## 2. Occupation analysis: one mean does not fix a pair

For the active 7s orbital, let `p0,p1,p2` be the probabilities of
0/1/2 electrons. The active 1-RDM gives the mean
\(n_s=p_1+2p_2\). The spin-orbital 2-RDM (or determinant grouping)
gives \(p_2=\langle n_{s\alpha}n_{s\beta}\rangle\). Therefore

\[
 p_1=n_s-2p_2,\qquad p_0=1-n_s+p_2.
\]

Without the 2-RDM, the exact allowed interval is
\(\max(0,n_s-1)\le p_2\le n_s/2\).
For the archived \(^{5}L^o\), \(n_s=1.8234659297\) so
\(0.823466\le p_2\le0.911733\). This bounds but does not
measure the amount of `7s¹` vs `7s⁰` configuration weight.

For the \(S=3\) six-electron septet, double occupation of any active
spatial orbital vanishes. Test `p2≈0`, not just `n_s≈1`.

**Non-obvious extension:** evaluate the joint distribution
\(P(N_f,N_d,N_s)\) from the **same** CI amplitudes. Conserve
\(N_f+N_d+N_s=6\); this reveals direct competition among the
`f³d¹s²`, `f³d²s¹`, and less obvious double-hole / f-transfer
sectors. Also record \(\operatorname{Cov}(N_s,N_d)\).
If `N_f` is effectively pinned at three, a negative covariance is
expected; its magnitude must be **measured**, not guessed.

Term-averaged natural occupations are not a substitute for these
sector weights: a pure angular multiplet averaged over its 17 or 19
components can display fractional natural occupations even without
strong configuration mixing.

## 3. Fixed-orbital test: does 7s² matter nonperturbatively?

For the same chosen \(^{5}L^o\) orbitals and the same 6-electron CAS
Hamiltonian, compare the restricted subspace `7sα=7sβ=1` with the
full CAS(6,13), both **within the targeted LS symmetry**:

\[
 \Delta E_{\mathrm{release}}
 = E_{\mathrm{full\ CASCI}}-E_{\mathrm{7s^2\ restricted\ CASCI}}\le0.
\]

This controls orbital relaxation and measures the variational effect of
allowing 7s holes at fixed orbitals. It does **not** separate unique
static and dynamic energies; combining it with sector weights can test
whether missing 7s configurations are a qualitatively important part
of the zeroth-order state.

## 4. Eight SC-NEVPT2 classes: topology, not a physical shell budget

`Sr`, `Si`, `Sijrs`, `Sijr`, `Srsi`, `Srs`, `Sij`, `Sir` are PySCF
strongly-contracted perturber classes. `Sr` and `Srs` do **not** create
an inactive-space hole; the other six do. In CAS(4,12), the 7s² pair
is inactive; in CAS(6,13), it is active and only the closed 6s²6p⁶
part stays inactive. Therefore comparing *inactive-hole* corrections
across these two CAS choices is a **change in bookkeeping** as well as
wavefunction physics.

For the **same CAS(6,13)** and root 0, the class-energy difference
`5Lo−7Mo` is about −51.153 mEh, whereas term-mean E2 gives
−51.141 mEh. The two most important class differences are `Sir`
(−14.949) and `Sr` (−13.737 mEh), followed by `Si`, `Srs` and `Sij`.
The six inactive-hole classes supply about 60.5% of the **signed
root-0 differential**, not 60.5% of the electron correlation energy.

Use both `energy` and `norm` for each class. The ratio
`class_energy/class_norm` can help prioritize anomalous classes, but
it is **not** a shell-specific excitation energy, an occupation
probability, or a uniquely extractable orbital denominator. For
matched classes, the exact identity

\[
 E_i=N_iR_i,\quad
 \Delta E_i=(N_{i,5}-N_{i,7})\overline R_i
 +(R_{i,5}-R_{i,7})\overline N_i
\]

is a convenient comparison of norms and ratios only. A microscopic
interpretation of `Sr` or `Sir` requires inspecting how the
internally contracted perturbers and Koopmans matrices are constructed.
If a shell-resolved view is attempted, use complete rotation-closed
angular blocks and check sums/invariance, otherwise say **unresolved**.

## 5. What can be concluded now?

**Observed:**

- An independent CAS(6,13) \(^{5}L^o\) reference exists in the stored
  results, despite lower-energy \(^{7}M^o\) at the CAS level.
- Activating 7s² changes the \(^{5}L^o\) CASSCF energy by −11.042
  mEh and external E2 by +8.342 mEh, leaving −2.700 mEh net.
- Across the two CAS(6,13) terms, the extra external stabilization
  of \(^{5}L^o\) over \(^{7}M^o\) exceeds the CAS ordering difference;
  the corrected septet-minus-quintet gap is +33.930 mEh.
- The active 7s population is 1.823466, which rigorously bounds
  7s² occupancy but does not uniquely fix its probability.

**Inferred, not yet established:**

- CAS(4,12) may already be sufficient for the **principal 5f/6d
  open-shell multiconfigurational structure** of \(^{5}L^o\), but
  the 7s-hole probability and fixed-orbital CASCI result are needed
  before calling those missing effects mostly perturbative.
- Larger extra dynamic stabilization of a state with an opposite-spin
  7s pair is physically plausible, but cannot alone explain the entire
  51 mEh because the terms have different orbital, spin and
  core–valence couplings.
- Any quantitative percentage of “static correlation captured” is
  **definition-dependent**; do not invent one from energy cancellation.

## 6. Order of calculation and reporting

1. Certify the same LS term, full set of components and orbital basis.
2. Read CI and 2-RDM occupations; compare all components and the
   joint \((N_f,N_d,N_s)\) distribution.
3. Perform the fixed-orbital `7s²` restriction/release CI experiment.
4. Check per-class NEVPT2 energies, norms and term-level spreads;
   only then investigate angular/radial channels in `Sr`/`Sir`.
5. Defer expensive CAS(6,N) expansion; resolve the present model
   ambiguity first.

One generated Markdown file and one CSV should be sufficient for
normal use. The detailed implementation plan belongs in
`REVIEW_AND_PLAN.md`; actual historical numbers live in
`term_correlation.json` and `vv.json` and are never retroactively
relabelled as fresh calculations.
