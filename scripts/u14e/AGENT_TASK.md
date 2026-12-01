# Coding-agent brief: U14e correlation and term identity (current)

> **Status in this repository (2026-12-01).** The external review's SECOND brief (the focused review, `AtomPy_U14e_focused_review.zip`), received verbatim below; it supersedes the first brief (git history, 5d5f633). Its Task 0 is done except the certified rerun (the brief's "Gate A": is the archived read reproducible and certifiable by committed code?) -- the checks, the code fixes and their two-axis review are map F17-F18 (`wayfinder/map.md`) and `logs/u14e_certify.log`; the rerun is ticket 50, the user's call. Tasks 1-4 wait for it; nothing was calculated beyond re-metering the archived wavefunctions as stored.

**Read first:** `README.md`, `scripts/u14e/README.md`,
`REVIEW_AND_PLAN.md`, `CORRELATION_ANALYSIS.md`,
`CORRELATION_AUDIT.md`, and the generating code/data:
`u14e_correlation.py`, `term_correlation.json`,
`vv/{routes,pricing,windows,cases,table}.py`,
`src/atomterm/perturb.py`, `VV.md` / `vv.json`, and their tests.

## Objective

Produce **reliable, interpretable measurements of the 7s occupation
sectors and the term-dependent NEVPT2 contributions** for
\(^{5}L^o\) and \(^{7}M^o\) of U14e, without inflating the codebase.
**Do not** run a large CAS(6,N) sequence until the existing six-electron
case is understood. Preserve the existing m-tied orbital and held-spin
route; do not replace the proven atomic term machinery.

## Invariants (must be maintained)

- A CAS(6,13) **\(^{5}L^o\)** result has `L²≈72`, `S²≈6`, odd parity,
  a complete 17-member term; \(^{7}M^o\) has `L²≈90`, `S²≈12`, odd
  parity, 19 members. Root index or `M_S=2` alone does not determine it.
- The archived term results come from one ECP/basis/reference and
  `as_solved` SC-NEVPT2 policy, but different terms may have **separate
  optimized orbital sets**. Do not mix own-optimum gaps with fixed-window
  comparisons or root-0 class energies with term-mean E2.
- `E_CAS-E_ROHF` is not a unique static energy; `E2` is not a unique
  dynamic energy; the eight Koopmans classes are perturber topologies,
  not shell-specific electron-energy allocations.
- Never change `term_correlation.json`, `vv.json`, numerical log
  contents, or the trusted ROHF checkpoint to make a narrative fit.
- Every new calculated result needs the exact code revision, PySCF
  version, command, reference/basis/ECP hashes and acceptance meters.
  The provided ZIP **does not** include the required ROHF/CI checkpoints.

## Task 0 — baseline and source safety (deliver first)

1. Locate and hash `elements/U14e/rungs/rohf.chk`; verify against the
   recorded `reference_hash`. Confirm the CI checkpoint files for
   `5Lo@6-13`, `7Mo@6-13`, and `5Lo@4-12m`.
2. Run `python -m compileall -q src scripts tests`,
   `python -m unittest discover -s tests/offline -v`, and
   `pytest -m fast` in the actual PySCF environment. Record failures
   honestly. Do not loosen a symmetry tolerance merely to pass.
3. Fix the two P0 code issues in the review: **post-solve LS identity
   gate before canonical save** and **no overwriting canonical data
   from partial `--states` runs**. Regression-test rejection cases.
4. Fix compatibility checks and term-mean versus root-0 bookkeeping
   without changing historical measurements. In particular validate
   `partition_policy`, solver/code settings and own-optimum/frozen
   comparison convention.

**Pause here if the trusted checkpoint is unavailable or term
certification fails.** Report exactly what blocks the next tasks.

## Task 1 — precise 7s occupation sectors (highest scientific return)

1. From each root's CI coefficients (not the published natural
   occupation eigenvalues), sum squared determinant amplitudes over
   mutually exclusive \(N_{7s}=0,1,2\) sectors. Save `p0,p1,p2` per
   component and the term mean/spread. Handle alpha/beta strings and
   complex coefficients correctly.
2. Verify independently by the 2-RDM:
   `p2=<n_(7s alpha) n_(7s beta)>`; `p1=n_7s-2p2`,
   `p0=1-n_7s+p2`. Check `sum(p)=1`, `p∈[0,1]`, and
   `p1+2p2=n_7s` within declared tolerance.
3. Build the **joint** `P(N_5f,N_6d,N_7s)` table, conserving six
   electrons, and report leading sectors, variance of `N_7s`,
   `Cov(N_7s,N_6d)`, and whether 7s holes are predominantly single
   or double. Use a shell-resolved orbital mapping certified in the
   actual m-tied MO basis; a sorted natural occupation list is not
   a column-indexed shell map.
4. Apply to **all 17** quintet and **all 19** septet components. For
   the high-spin septet, verify `p2≈0`; for quintet, compare the
   computed `p2` against the known 82.347–91.173% bound. Provide
   synthetic CI unit tests for `s²`, `s¹a¹`, `a²` (plus mixed states).

**Deliver:** a small extension of existing `term_correlation` records
(or a separate *derived* file keyed by state/root if historical schema
migration would be unsafe), tests, a short section in the generated
scientific report. Avoid a new package or class framework.

## Task 2 — fixed-orbital 7s² restriction experiment

1. With one certified \(^{5}L^o\) CAS(6,13) orbital basis, create a
   projector onto determinants with both `7s alpha` and `7s beta`
   occupied; diagonalize the same six-electron Hamiltonian within
   that subspace and the unrestricted full CAS for the **same LS
   term**. Do not separately re-optimize orbitals or change the
   inactive-core convention.
2. Report `ΔE_release = E_full − E_fixed_7s2`, and any changes in
   occupation-sector probabilities. Confirm the restricted solution
   has `p2=1`; check variational ordering and `L²`, `S²`, parity.
3. Provide the determinant-mask code as **one small, tested function**
   close to the U14e experiment; extract into `src/atomterm/` only if a
   second genuine consumer appears. Do not write a second FCI solver.

**Deliver:** one reproducible fixed-orbital numerical comparison.
Do not call it a pure static-correlation energy.

## Task 3 — prioritized NEVPT2 class explanation

1. Reproduce class energies and norms of root 0 on both terms;
   root-0 class Δ(5L−7M) is −51.153 mEh, versus the term-mean Δ
   −51.141 mEh. Reconcile all eight class sums with the scalar kernel.
2. Inspect `Sir`, `Sr`, `Si`, `Srs` first. Use the existing offline
   `correlation_audit.py` as the **only** reporting path (one Markdown,
   one CSV), adding columns only with a documented need.
3. Understand the PySCF strongly contracted norm definition before
   attempting to interpret `E_class/norm`. The audit's symmetric
   norm/ratio split is an exact algebraic identity but **not** a
   unique physical decomposition of couplings versus denominators.
4. If affordable, instrument angular/radial contributions **within
   a complete degenerate m block** for `Sr` and `Sir`. Verify the
   aggregate is invariant to benign orbital rotations and sums to
   the original class. If not defensible, present it as an unresolved
   contracted-class difference; do not fabricate 7s-specific energies.

**Deliver:** ranked, signed contribution comparison and a short
explanation of what is observed and what remains a hypothesis.

## Task 4 — presentation and handoff (no new infrastructure)

- Keep both READMEs concise. `REVIEW_AND_PLAN.md` is the canonical
  detailed review, `CORRELATION_ANALYSIS.md` the methods note,
  `CORRELATION_AUDIT.md` the **generated** offline evidence.
- `TERM_CORRELATION.md` and `VV.md` remain generated from their
  established sources. Do not reformat numerical data manually.
- Include one JSON provenance/acceptance ledger **only when new
  PySCF runs are actually done**, not a speculative database schema.
- Finish with: implemented changes, tests and numerical outcomes,
  unresolved questions, exact commands, and a short observation vs
  inference table.

## Acceptance criteria

1. No mixed term, policy, energy-average or source comparison is
   silently published.
2. `p0,p1,p2` and joint occupations normalize and agree with 1-/2-RDM
   and all LS components; the anomalous 7s promotions are quantified.
3. The restricted-versus-unrestricted CI test uses **identical**
   orbitals/hamiltonian and identifies the same LS term.
4. NEVPT2 class decomposition agrees with its scalar correction;
   any shell interpretation is backed by an actual channel-level test.
5. The codebase grows minimally: no new framework, no new dashboard
   dependency, no speculative abstraction, no broad CAS ladder yet.
