# U14e: independent code review and staged research plan

> **Status in this repository (2026-12-01).** The external review's second pass, written without PySCF or the rungs; received verbatim below (it supersedes the first review, git history 5d5f633). Verified here -- map F17, F18: Phase A's checks (the rung, the basis and the ECP hashed against the store; the three commands in the PySCF environment; the archived wavefunctions re-metered through the term gate, 4 of 4 clean, `logs/u14e_certify.log`), its P0 and P1 fixes with regression tests, then the two-axis review of that code and its simplification. NOT done: the certified rerun (the plan's "Gate A") and Phases B-E -- the user's call (ticket 50).

**Review:** 2026-12-01, based on the uploaded `AtomPy-u14e-pure-5L.zip` snapshot.  
**Primary evidence:** `scripts/u14e/term_correlation.json` (19 records),
`vv.json`, `TERM_CORRELATION.md`, `VV.md`, the source implementation, tests,
and logs. The audit report `CORRELATION_AUDIT.md` is reproduced entirely from
that JSON. **No new PySCF calculation was run during this review**: this
container has no PySCF and no archived `elements/U14e/rungs/rohf.chk`.

## Executive decision

**Keep the currently working term-resolved CAS(6,13) solution. Do not start a
CAS(6,N) ladder.** The next scientific questions are cheaper:

1. What are the actual \(P(7s^0)\), \(P(7s^1)\), \(P(7s^2)\) and the
   **joint** \((N_{5f},N_{6d},N_{7s})\) occupation-sector weights of the
   spin-pure \(^{5}L^o\) state? Is the departure from 7s² principally
   **single** or **double** promotion?
2. How much does allowing those 7s-hole configurations lower the **same
   LS term in the same fixed orbital basis**? Keep the s² sector restricted
   in one CASCI and release it in another; avoid confounding with separate
   orbital relaxations.
3. Why do the `Sr` and `Sir` **external** NEVPT2 classes stabilize the
   \(^{5}L^o\) state more than \(^{7}M^o\)? Inspect their norm and
   effective energy behavior, then only *if technically supported* inspect
   angular/radial contributions. Do not call a Koopmans class a 7s-energy.

These answer the current physics more directly than another large orbital
optimization. The source of truth remains the measured JSON; added output is
**one lightweight offline Markdown report and one CSV**, not a second result
database or a new analysis framework.

## 1. What the current data really establish

### 1.1 One term, changed CAS: a partition/relaxation test

`5Lo@4-12m → 5Lo@6-13` (both at their own optimized windows, mEh):

| Difference (to − from) | ΔE_CAS | ΔE2, term mean | Δtotal |
|---|---:|---:|---:|
| Same \(^{5}L^o\), CAS(4,12) → CAS(6,13) | −11.042 | +8.342 | **−2.700** |

This is evidence that moving the **occupied** 7s pair into the CAS changes
the distribution of the model-space and external corrections. It is **not**
an exact 11 mEh of static correlation (both orbital optimization and
configurational freedom change) and not a quantitative static-correlation
percentage.

### 1.2 Two terms, matched six-electron CAS: a differential correlation test

`7Mo@6-13 − 5Lo@6-13` (term-mean E2; own optima, mEh):

| Difference | ΔE_CAS | ΔE2 | Δtotal |
|---|---:|---:|---:|
| \(^{7}M^o - {}^{5}L^o\) | **−17.211** | **+51.141** | **+33.930** |

The septet is lower at the CAS level but higher after NEVPT2. Do **not**
claim that the extra 51.141 mEh belongs only to two 7s electrons. Spin,
7s/6d configuration, active densities, core–valence couplings, and optimized
orbital sets differ at the same time. For a common-window comparison, the
retained frozen-root calculations give positive corrected gaps of about
29–38 mEh; they strengthen the sign inference, not a basis-limit accuracy
claim. Spin–orbit and experimental-centroid comparisons remain separate.

### 1.3 Unusual and useful: a *rigorous* bound from an incomplete density

`electrons_per_l()` in `u14e_correlation.py` builds an **active** spin-summed
1-RDM, transforms it to the AO representation and contracts with the AO
overlap restricted to a definite angular `l` sector. This is a metric
population of the selected active `l` subspace, **not** a Löwdin atomic
population. The independently stored `natural_occupations` are eigenvalues
of the **term-averaged active 1-RDM**, not the same diagnostic.

The six-electron window has **one** active 7s-like spatial orbital. For
\(^{5}L^o\) its stored \(n_{7s}=1.8234659297\). Define `p0`, `p1`,
`p2` as the probabilities of 0, 1, 2 electrons occupying it. From
`p0+p1+p2=1` and `n_s=p1+2p2`, without any CI amplitudes:

- \(0.823466\le p_2\le0.911733\), **82.347–91.173%**;
- \(0.088267\le1-p_2\le0.176534\), **8.827–17.653%** not doubly occupied;
- the data do **not** determine the single-vs-double-promotion split.

For \(^{7}M^o\), the maximum-spin \(S=3\) six-electron state cannot
have a doubly occupied **active** spatial orbital. Thus `p2 = 0`, and
`p1 ≈ n_s = 0.999547`; the tiny remainder is an empty-7s probability.

The old U14e README reported a ~0.15 `7s→6d promotion weight` without a
traceable probability measurement in `term_correlation.json`. The revised
README intentionally omits that number until the sector weights are read
from the CI vectors. It may be physically plausible, but it is **not**
recoverable from `n_s` alone.

A complementary measurement is the **joint distribution**
\(P(N_f,N_d,N_s)\). Because the active electron number is six,
\(N_f+N_d+N_s=6\), and the observed mean f population is very close to
three. That makes 7s–6d occupation **anticorrelation** a good hypothesis,
not a fact yet established by a covariance. Calculate
\(\operatorname{Cov}(N_s,N_d)\), \(\operatorname{Var}(N_s)\), and the
leading joint sectors on the same CI expansion. This distinguishes
`f³d¹s² ↔ f³d²s¹` from transfers involving f and from two-electron 7s
removal. For an angularly closed and complete LS multiplet, compare the
result across **all** 17 components, not only root 0.

### 1.4 What the eight NEVPT2 classes do and do not mean

On the *root-0* price for \(^{5}L^o - {}^{7}M^o\) in CAS(6,13),
\(\Delta E^{(2)}=-51.153\) mEh; the **term-mean** difference is
\(-51.141\) mEh. The class totals and state averages should stay
explicitly different.

| Class / grouping | Root-0 difference, 5L − 7M (mEh) | Reading |
|---|---:|---|
| `Sir` | −14.949 | largest class contribution |
| `Sr` | −13.737 | second largest |
| `Si` | −7.804 | another sizable difference |
| `Srs` | −6.445 | remaining no-inactive-hole channel |
| `Sij` | −5.906 | additional inactive-hole difference |
| `Sijr`, `Srsi`, `Sijrs` together | −2.312 | smaller signed net |
| **All classes** | **−51.153** | reconciles exactly to root-0 E2 |

The six classes **with** an inactive-space hole contribute **−30.971 mEh
(60.5%)** of this signed difference; the other two contribute
**−20.182 mEh (39.5%)**. These are **perturber-space partitions** of a
state-specific SC-NEVPT2 calculation, not six uniquely core-correlation
energies and two uniquely 7s-correlation energies. On CAS(6,13), 7s is
**active**, so an *inactive* index never labels a 7s hole.

The `Sr` and `Sir` class **norms** also differ. A useful algebraic
inspection, written into `CORRELATION_AUDIT.md`, sets
`R = class_energy / class_norm`. Then

\[
\Delta E = \Delta N\,\bar R + \Delta R\,\bar N.
\]

On the stored numbers, for `Sr` approximately **−12.61** of its
−13.74 mEh difference appears in the `Δnorm` term, and for `Sir`
**−11.23** of −14.95 mEh. This is a *descriptive identity*, not
an independently defined split of coupling strength and Dyall
energy denominator. **Investigate large norm differences first**;
do not call `E/norm` the excitation energy of a particular orbital.

## 2. Source inspection and engineering review

The Python AST survey covered **42 files / ~19,200 lines** in
`src/atomterm/` and `scripts/u14e/`; syntax compilation passed for
`src/`, `scripts/`, `tests/`. The deepest inspection targeted the
routes, window builders, `u14e_correlation.py`, NEVPT2 adapter,
verification-table generation and connected tests. Other physics
modules were surveyed for layering, public interfaces and run paths;
this **is not** a claim of independent proof of their numerical
algorithms. Full pytest collection cannot run without PySCF.

### Confirmed problems / improvements in order of importance

**P0 — term-state identity is reported, not always gated before saving.**  
`u14e_correlation.py::solve()` calls `radial_sa(..., strict=False)` and
`record()` accepts any returned certificate with a nominal term label.
The archived runs are consistent, but a future root flip, incomplete
term or symmetry failure could still be written under a requested term
name. **Fix:** add a small `require_certified_term(sol, term, n)` gate
before `dump()` and before canonical JSON: check spin, \(L^2\),
parity, completion, closure, CI residual and the tracked-level status
according to existing meters. Record a failure separately; never
publish an uncertified state in a term-comparison table. Keep
`strict=False` only if needed for diagnostics *before* a final gate.

**P0 — exploratory subset calls can overwrite the committed result store.**  
`u14e_correlation.py::main()` accepts `--states` but always writes
`term_correlation.json`, `TERM_CORRELATION.md` and `.csv`. A single-state
probe can thus replace a complete 19-record campaign with a partial
set. **Fix:** make the canonical output writable only for the full
named campaign; require `--output-prefix` (or a distinct explicit
output directory) for a subset. Add an overwrite safety test with a
read-only fixture. Do not implement a general experiment registry.

**P1 — the comparison guard checks too little provenance.**  
`comparison_compatible()` compares reference/basis/ECP hashes,
route, tie and a cycle-capped marker, but not `partition_policy`,
`hamiltonian`, convergence certification/term purity, or solver/code
identity. **Fix:** require the same explicitly relevant provenance
before accepting a **partition-sensitive** ΔE2. A cross-term gap
must identify both term keys and whether it uses independent optima
or one common window. For same-term comparisons keep both identity
and target-space certification.

**P1 — `total_term_meh` mixes root-0 CAS energy with mean E2.**  
`record()` sets `e_cas_meh = states[0].e_ref − E_ROHF` and then
`total_term_meh = e_cas_root0 + mean(E2_roots)`. This is close for an
exactly degenerate term, but not a mathematically consistent
**term-mean total** when the CAS roots split. **Fix:** store separate
`e_cas_root0_meh`, `e_cas_term_mean_meh`, `e2_root0_meh`,
`e2_term_mean_meh`, `total_root0_meh`, `total_term_mean_meh`; compute
means from matching per-root quantities, and render each convention
explicitly. Do not change historical JSON values in place; migrate
only for newly produced runs or provide an explicit versioned view.

**P1 — one frozen-state comparison mixes readouts.**  
In `render()`, the frozen-level table compares a frozen root-0 total
against `parent['total_term_meh']` (a term-mean price) while other
terms use root-0 energies. **Fix:** root0−root0 inside a single fixed
window, or termmean−termmean for two complete multiplets. The current
numerical difference is likely small for an m-tied pure term but the
contract should not depend on accidental degeneracy.

**P1 — misleading gap direction in the old U14e README.**  
The previous table said `⁷M° − ⁵L°` but displayed the opposite
differences `+17.211 / −51.141 / −33.930`. **Fixed in this pass**:
correct positive **+33.930 mEh** is the corrected gap
`⁷M° − ⁵L°`. Add a regression test for label/sign consistency.

**P1 — reproducibility fingerprint is narrower than its name.**  
`RUN_HASH` uses input-file hashes, PySCF version and `tie` but not
specific state selection, code revision, solver settings or orbital
start. Thus two distinct runs can share a `run_hash`. The `meta` record
*does* contain a commit and command, but the hash is not a unique
run identifier. **Fix:** explicitly distinguish a stable **input
fingerprint** from a **run manifest digest** and include the actual
settings (and code version) in the latter. Keep the existing hashes
in legacy data; do not pretend they meant something else.

**P2 — global mutable PySCF NEVPT2 threshold.**  
`vv/pricing.py::partition_as_solved()` temporarily modifies
`pyscf.mcscf.casci.FRAC_OCC_THRESHOLD`, restoring it with
`finally`. This is acceptable in the current **single-process,
sequential** CLI but is not thread-safe. **Fix:** document sequential
pricing and keep the context tightly scoped; only isolate in a
worker process if parallel pricing becomes a real requirement.

**P2 — angular/shell identifiers and cached orbitals.**  
`vv/windows.py::{pair_mo,s_column}` uses AO labels followed by an
S-metric character check. This has worked for the current trusted
reference but is sensitive to changes in AO label conventions and
radial source. Before reuse, cross-check the **projected s weight**
and orbital overlap against the selected reference's s pair. The
minimal `vv/cases.py::_BASE` is cached by `id(sub)`, which could be
reused by a new substrate in a long-lived Python process; keep the
single-substrate assumption explicit, or make its cache lifecycle
run-scoped. No generalized cache framework is needed.

**P2 — `ClassRow.e_per_norm` documentation gave an unsupported physical
interpretation.** The old text said a small |E/norm| implied a small
denominator. That is not generally justified, and in a simple
`E≈−N/Δ` analogy it points in the opposite direction. **Corrected in
this pass**: the ratio is only a comparison diagnostic until the
SC-NEVPT2 class definitions are examined.

**P2 — root-0 vs term-mean class output is too easy to confuse.**  
`u14e_correlation.py::price()` computes all scalar E2 corrections,
but only root 0's eight class contributions. This is valid if clearly
labelled, but cannot independently establish whether each class is
invariant across the degenerate term. **Fix:** for one or two key
runs, price each component's classes as a **targeted verification**;
record class mean/spread. Add such output only if observed spreads
are scientifically meaningful; otherwise keep the summary small.

### Existing protections to retain (do not rewrite)

- `vv/windows.py` has `ActiveSpace.certify` for orthonormality,
  electron counts and window closure; the m-tied radial construction
  deliberately preserves the angular manifold.
- `vv/routes.py` has spin holding, cold-spectrum re-reading, term
  identity meters, and `residual_norm`; build the final acceptance
  gate on these **existing** instruments.
- `vv/pricing.py` keeps active-MO populations distinct from sorted
  natural occupations and offers the `as_solved` pricing policy.
- `src/atomterm/perturb.py` exposes all eight Koopmans classes and
  checks against the PySCF kernel in existing tests.
- `vv/table.py` already produces `VV.md` from `vv.json`, with the
  major/minor separators. Avoid editing generated energies by hand.

### Architecture budget

| Need | Minimal implementation | Explicitly avoid |
|---|---|---|
| Sector probabilities | One function over CI vectors + orbital indices; one record field with `p0,p1,p2` and joint shell-sector weights | New wavefunction/occupation class hierarchy |
| Fixed-7s² test | One small CASCI projection/sector selection with a preserved-L/S check | A second complete CAS solver |
| NEVPT2 visualization | Existing class records → **one offline script**, Markdown + CSV (implemented) | Database, dashboard framework, duplicate JSON store |
| Provenance comparison | Strengthen existing `comparison_compatible` and manifest | New general workflow orchestrator |
| Findings and reproduction | One maintained plan plus short READMEs | Several overlapping reports with contradictory status banners |

Stop adding abstractions when there is only one caller. Prefer a
named pure function and a test. Keep `src/atomterm/` for reusable
atomic methods; experiment-specific presentation and 7s choices stay
in `scripts/u14e/`.

## 3. Execution plan (phases are gating, not just chronological)

### Phase A — reproducibility and safe storage (P0)

**Actions:**

1. In the actual PySCF environment, hash and verify
   `elements/U14e/rungs/rohf.chk` against the stored
   `reference_hash`. Confirm basis/ECP hashes, solver version,
   convergence and active-orbital ordering. Never overwrite this
   trusted reference.
2. Add the post-solve **term gate** before canonical serialization.
   Verify the 17 components of `5Lo` and 19 of `7Mo`, \(L^2\),
   \(S^2\), parity, closure, spread and eigenvector residual.
3. Protect the canonical store against subset overwrites and strengthen
   comparison compatibility, including the pricing convention and
   whether the state is an own-optimum or frozen common-window readout.
4. Fix the term-mean/root-0 energy conventions **only for new data**.
   Preserve archived `term_correlation.json` and original logs as an
   immutable reference for comparisons.

**Gate A:** successful rerun reproduces the stored identified terms
within declared numerical tolerances; a deliberately switched root,
wrong E2 policy or partial run is refused **before** publication.

### Phase B — occupation sectors and wavefunction character (highest scientific value)

**Actions:**

1. Reopen each `review_<tag>.chk` with its exact orbital ordering,
   CI normalization, active sector and full `L/S` certificate. The
   uploaded archive does **not** contain these checkpoint files.
2. Use the alpha/beta determinant occupation strings to sum
   `|C_{Iα,Iβ}|²` by `n_s ∈ {0,1,2}` and by joint
   `(N_f,N_d,N_s)` sector. For complex coefficients use `abs(c)**2`;
   never square and sum *configuration labels* in a way that double
   counts equivalent determinant sets.
3. Independently compute `p2=<n_sα n_sβ>` using a 2-RDM and verify
   `p0+p1+p2≈1` and `p1+2p2≈1.823466`. Cross-check with the
   active shell-population `Tr[D_l S_l]` and the total active electron
   count (six). A two-spin-polarized test CI should be used to catch
   factor-of-two mistakes.
4. Repeat for *each component* of the 17-root \(^{5}L^o\) multiplet;
   report mean and max-min variation (the s-shell occupation is a
   scalar for a rotation-closed term). For the six-active-electron
   \(^{7}M^o\) test `p2≈0` and `p1≈0.999547`.
5. Report leading joint sectors and
   `Var(N_s)`, `Cov(N_s,N_d)`. Explain whether singly emptied 7s,
   doubly emptied 7s or redistribution involving 5f dominates.

**Gate B:** all probabilities nonnegative and normalized; the two
independent computations of `p2` agree to controlled CI accuracy,
shell sums equal six, and symmetry-related components agree. Record
an *actual* 7s→6d promotion weight only when its joint sector has
been measured, not estimated from \(n_s\).

### Phase C — fixed-orbital test of the 7s-pair restriction

**Actions:**

1. Take one converged \(^{5}L^o\) CAS(6,13) orbital basis, unchanged.
   Build a CI projector retaining the determinants with **both**
   `7sα` and `7sβ` occupied. The remaining four electrons inhabit
   the 12 5f+6d orbitals, but all energies must be evaluated using
   the **same original six-electron Hamiltonian**, including 7s
   Coulomb/exchange effects. Do **not** compare separately optimized
   wavefunctions here.
2. Diagonalize the projected Hamiltonian in the target `L=8,S=2`
   symmetry sector; compare it to the unrestricted CAS(6,13)
   solution for that same LS term.
3. Report `ΔE_release = E_full − E_fixed-7s²` and changes in
   occupations and the target-state projector. The variational
   expectation is `ΔE_release ≤ 0` when the same symmetry target
   and basis are actually used.
4. Optionally price the *resulting* references with E2 only after
   they are certified and the perturber space is consistently
   defined. Do not label `ΔE_release` as a pure static energy.

**Gate C:** projection really enforces `p2=1` on its restricted CI,
there is no change in MOs or Hamiltonian, and the proper target term
remains identified. Publish an isolated numerical result only after
this gate passes.

### Phase D — explain the NEVPT2 differential *without expanding CAS*

**Actions:**

1. On the existing CAS(6,13) state pairs, verify eight class sums,
   both root-0 and term-mean conventions, E2 policy and class norms.
   Reproduce the offline table first (`correlation_audit.py`).
2. Focus on the four classes `Sir`, `Sr`, `Si`, `Srs`, which explain
   most of the *difference*. For each, save its energy and the
   PySCF-defined norm; document how strongly contracted vectors
   are built before assigning physical shell labels.
3. Use norm/energy-per-norm **only as a descriptive screening
   identity**. If the internals support a defensible angular/radial
   split, test an aggregation over complete degenerate m-partner
   blocks (e.g. active→virtual with virtual `l` recorded), checking
   invariance under harmless orbital rotations. Otherwise stop and
   report a **method-specific unresolved channel**, not a 7s result.
4. Interpret core-inactive-hole contributions only with the current
   partition: CAS(4,12) has **ten inactive electrons including 7s²**;
   CAS(6,13) has **eight inactive 6s²6p⁶ electrons**. Their class
   labels are not interchangeable at the shell level.
5. Compare term gaps in the frozen **same-window** results to own-optimum
   results to quantify orbital relaxation effects. Do not use the
   experimental centroid as a tight error bound until spin-orbit and
   basis sensitivities are addressed.

**Gate D:** every number is tied to term, root or term mean, active
space, orbital source and policy; all class rows sum to the E2 that
was actually computed. Any claimed 7s mechanism must have a shell-
resolved or occupation-sector test behind it.

### Phase E — documentation and hand-off

- Keep `README.md` and `scripts/u14e/README.md` **brief navigation**.
- Treat `term_correlation.json` and `vv.json` as **historical
  measured stores**, not files for an agent to "repair" numerically.
- Generate `CORRELATION_AUDIT.md` + `NEVPT_CLASS_DELTAS.csv` from the
  JSON with `correlation_audit.py --write` (already implemented).
- Keep `TERM_CORRELATION.md` and `VV.md` generated by their own
  established writers; don't manually patch their data rows.
- For every new calculation, save the code revision, basis/ECP/reference
  hashes, settings, accepted term certificates and the exact command.
- End with a scientific two-column ledger: **observed** vs **inferred / pending**.

**Gate E:** the scripts are repeatable, docs have a single navigational
entry point and no incorrect gap signs, and independent offline
readouts agree with canonical stored data.

## 4. Verification performed here and limitations

- `python -m compileall -q src scripts tests` — **PASS**.
- `python scripts/u14e/correlation_audit.py --write` — **PASS** on
  **19** historical records and eight class energy sums each.
- `python -m unittest discover -s tests/offline -v` — **6 PASS**, no
  PySCF required.
- `pytest -m fast --collect-only` — **BLOCKED** at `tests/conftest.py`
  (`ModuleNotFoundError: pyscf`). No quantum-chemical rerun, CI-sector
  extraction or fixed-orbital CASCI calculation was possible here.
- Root/U14e READMEs were shortened and the signed term gap corrected;
  the `ClassRow.e_per_norm` docstring was neutralized. Source JSON,
  archived tables and logs were intentionally **not modified**.

The next implementation agent should read `AGENT_TASK.md` and carry out
Phase A before accepting any new Physics conclusions from Phases B–D.
