> **Status in this repository (2026-12-01).** The external review's implementation brief, received verbatim; its phases are executed in the user's order of 2026-11-30 through the wave's tickets 47 + 49 (done and retired 2026-12-01: map F14-F16). What it could not run in the reviewer's environment was run here.

# AtomPy coding-agent brief: U14e review and follow-up implementation

**Task owner context:** The repository provides atomic term analysis through
ROHF/UHF → CASCI/CASSCF/SA-CASSCF → strongly contracted NEVPT2. The immediate
scientific question is how to diagnose static/non-dynamic correlation versus
remaining external correlation when changing the U14e CAS. The user also
wants robust term-resolved calculations, reliable occupations, and a concise
but informative generated verification table.

## Non-negotiable instructions

- Read `README.md`, `scripts/u14e/README.md`,
  `scripts/u14e/REVIEW_AND_PLAN.md`,
  `scripts/u14e/CORRELATION_ANALYSIS.md`, `scripts/u14e/VV.md`,
  `scripts/u14e/vv.json`, and the involved source/tests **before editing**.
- Preserve the original `vv.json` and archived logs as **historical
  evidence**. Never rewrite a scientific energy merely to make tables
  smoother. Regenerate `VV.md` only from validated store records.
- Keep every claim tied to a source, run manifest, or a test. Mark hypotheses
  distinctly from reproduced results. Never claim a PySCF computation ran
  unless you actually ran it and recorded its output and versions.
- **⁵L has `S=2,L=8` (`S²=6,L²=72`)**. The archived free-SA `(6,13)`
  result is approximately **⁷M** (`S²=12,L²=90`), not ⁵L. Do not use it as
  a ⁵L convergence point. `M_S=2` and D2h alone do not ensure `S=2,L=8`.
- Do not call `E_CAS-E_ROHF` an intrinsic "static correlation energy", nor
  identify all of NEVPT2 with a uniquely defined "dynamic energy".
- Isolate **scientific changes** (solver/model-space) from **diagnostic,
  documentation, and display changes** in separate, reviewable commits.
- Explicitly state what could not run when checkpoints or PySCF are absent.

## Phase 0 — inventory and execution environment

1. Inventory `scripts/u14e/*.py`, `scripts/u14e/vv/*.py`,
   `src/atomterm/{casscf,operators,windows,perturb,core}.py`, and related
   tests. Check `pyproject.toml` and the installed PySCF API/version.
2. Locate and hash `elements/U14e/rungs/rohf.chk`; if missing, stop any
   attempt to *reproduce archived* U14e numbers. A new SCF solution must
   create a **distinct run/provenance ID**, not masquerade as the trusted rung.
3. Capture environment, command line, basis, ECP, convergence thresholds,
   occupation/NEVPT2 policy, and input-file hashes.
4. Run compile checks and `pytest -m fast`; report successes, failures and
   skipped chemistry tests separately. Do not force all tests to pass by
   weakening physical assertions.

Deliverable: environment manifest and a short baseline status report.

## Phase 1 — safe diagnostic patches and display

1. Verify/retain `vv.pricing.orbital_populations(state)` using **active
   MO 1-RDM diagonals**, not the AO `mc.make_rdm1()` matrix. Keep sorted
   natural occupations under a separate name. Correct `s_pair` and the
   appended-channel screen, add regression tests with known CI vectors.
2. Ensure cycle-capped or nonfinite variants are excluded from `MINIMAL`
   E_SA ranking; add test of the size-minimum baseline.
3. Keep the table as **one scan-friendly Markdown table** with `===`
   between method classes and subtler `---` between free/pinned routes or
   plain/@r1/m families. Implement the separators in `vv/table.py`, not
   by hand-editing `VV.md`. Check exact 10-column row layout and no store
   changes. Do not add columns until a row-provenance schema is ready.
4. Keep root `README.md` short and point to U14e technical documents.
5. Fix variant `--from` resume collisions using a stable full-run key,
   not only `(stage, name)`. Provide backwards-compatible reading of old
   logs while refusing ambiguous cross-configuration reuse.

Acceptance: pure regressions pass; table generator is idempotent and
deterministic; previously reported numeric energies are unchanged.

## Phase 2 — term-resolved CAS(6,13) diagnostics

1. Using one fixed trusted reference, construct `(4,12)m`, `(6,13)m`,
   `(6,13)@r1`, and the as-built `(6,13)` separately. Preserve their
   construction labels and check the core/active/virtual partitions.
2. Run frozen CASCI with enough roots to see **all 19 components of ⁷M**
   and the **17 components of ⁵L**, plus other nearby terms if needed.
3. Save per-root E, `L²`, `S²`, `n_f`, `n_d`, `n_s`, dominant
   configuration/CSF weights, degeneracy spread, and closure meters.
4. Build a verified **spin-pure, term-selective** state-averaging protocol.
   If using `fix_spin_` as a prototype, independently verify final `S²`;
   a spin penalty is not an exact L projector. Do not assume the first
   17 energy roots are ⁵L when ⁷M lies below.
5. Track the *whole target subspace* under orbital updates; cold re-solve
   with a wider spectrum, independent of warm-start guess. Mark root
   flipping and uncompleted/changed terms as **failure or alternative
   term**, never successful ⁵L optimization.
6. Permit explicitly *excited* ⁵L optimization when lower ⁷M exists;
   identify by symmetries **and** valence configuration (7s/6d/5f).

Acceptance: target ⁵L retains 17 components, all with `L²≈72`, `S²≈6`,
matching valence populations and a complete/independent cold-spectrum
certificate. Publish alternative ⁷M as a separate identified solution.

## Phase 3 — orbital and eigensolver validity

1. Derive and implement an optional radial parameterization with **one
   rotation for all magnetic `m` partners** of a fixed `l`; compare it
   to the present per-`(l,m)` mask and preserve exact core closure.
2. Implement a matrix-free CI eigenvector residual
   `||(H_CAS-E_CAS)CI||` consistent with the inactive core energy
   convention; retain orthonormality and `<CI|H|CI>` checks.
3. Add synthetic and small-atom tests for rotations breaking `L`,
   intra-degenerate-manifold gauge transformations, and state swaps.
4. Add a memory estimate and configurable cap before dense eigensolves.
5. Add S-metric atomic-character/overlap checks to supplement dominant
   AO-label selection of 7s and virtual channels.

Acceptance: independent tests detect intentionally broken angular closure,
incorrect CI vectors and wrong orbital/population mappings.

## Phase 4 — NEVPT2 audit and scientific analysis

1. Implement `scripts/u14e/u14e_correlation.py` (or equivalent) with
   **one machine-readable record per root and partition policy**.
2. For a fixed CAS reference and identical orbitals/CI, compute both
   PySCF default and **as-solved** NEVPT2 prices, recording
   `FRAC_OCC_THRESHOLD`, natural occupations and `resorted` count.
3. Extract the eight classes `Sr`, `Si`, `Sijrs`, `Sijr`, `Srsi`,
   `Srs`, `Sij`, `Sir` using `atomterm.perturb.nevpt2_rows_on`,
   including **energy and norm**. Confirm sum equals the scalar E2
   within a documented tolerance for each policy.
4. First verify the existing **offline** historical parser
   `scripts/u14e/summarize_historical_classes.py` against
   `logs/probe_u14e_e2_radials.log` and the published totals.
   Its parsed historical CSV must never be treated as a fresh result.
5. Group classes with (`Si`, `Sijrs`, `Sijr`, `Srsi`, `Sij`, `Sir`)
   and without (`Sr`, `Srs`) inactive-hole indices. Label these
   *perturber-space groups*, **not** unique core/dynamic/static
   physical energies. Consult `CORRELATION_ANALYSIS.md`.
6. Compare compatible, state-certified expansions `m+s`, `m+p`,
   `m+d`, `m+f`, `m+f+d` with common reference, radial source, LS
   identity and pricing policy. Save deltas of CAS energy, E2, class
   energies/norms and total energy. Identify scheme sensitivity and
   near-empty-active repartition effects.
7. Perform an optional controlled inactive-shell correlated/frozen
   sensitivity test if supported; identify exact shells and policy.
8. For two different states, report **differences** in E2 and resulting
   excitation/term gaps, not just absolute perturbative corrections.
9. Only after these steps, consider entropies, mutual information or
   configurations/CSFs from an adequately broad pilot wavefunction as
   **diagnostics** of multiconfigurational character, not an exact
   energy decomposition.

Acceptance: per-class energies sum exactly to each priced E2 to verified
precision; every comparison is validated for a matching reference, term,
solver and partition; metadata/plots never label `E2` as exact dynamic
correlation.

## Phase 5 — release notes and artifacts

Produce (a) a short implemented-vs-pending changelog, (b) code/tests
patches, (c) re-rendered VV.md with separators, (d) a new
**term-resolved correlation class table** (CSV/JSON/MD), (e) run manifests
and command lines, and (f) a scientifically cautious summary of whether
target ⁵L energy is stable under each controlled CAS expansion.

Separate **historically observed** and **freshly reproduced** values;
state uncertainties, failures, and basis/relativistic limits. For U,
consider spin-orbit physics separately before making experimental term-order
claims.

## Suggested commands (when prerequisites are available)

```bash
python -m compileall -q scripts/u14e src
pytest -m fast
python scripts/u14e/u14e_vv_ladder.py --cases '(4,12)@r1' --routes casci,sa
python scripts/u14e/u14e_vv_screen.py --base '(4,12)@r1' --channels 8s 7d
python scripts/u14e/u14e_vv_variants.py --summary --from logs/u14e_vv_variants.log
```

Before running additional expensive chemistry, write the run manifest and
estimate memory/CPU required for the selected CI dimension. Follow the
existing writer/ledger contracts and add scientific modes as new routes
instead of silently changing the meaning of historical `free@pur` rows.
