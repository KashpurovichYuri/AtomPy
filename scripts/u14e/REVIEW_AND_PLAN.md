> **Status in this repository (2026-12-01).** An external review, written without PySCF or the rungs; received verbatim below. Verified here: map F14 (`wayfinder/map.md`) -- the three diagnostic defects confirmed against git history and fixed (284b0e4), the environment manifest (`logs/probe_u14e_manifest.log`), the (6,13)@r1 s-pair gate re-read 1.9207. Its phases were executed through the wave's tickets 47 + 49 (done and retired 2026-12-01: map F14-F16).

# U14e code review and step-by-step remediation plan

**Review date:** 2026-12-01
**Scope:** the source archive `AtomPy-master.zip`, especially `scripts/u14e/`, its
`vv/` package, published `vv.json`, `VV.md`, relevant `src/atomterm/` interfaces,
`tests/unit/test_u14e_*`, and retained experimental logs.
**Status labels:** **CONFIRMED CODE DEFECT** = demonstrated from source;
**CONFIRMED RESULT** = explicit in committed data/logs, not reproduced here;
**RISK** = plausible code/physics concern requiring an executable test;
**DESIGN CHANGE** = proposed, not implemented in the present patch.

## Executive conclusions

1. A fixed high-spin projection is **not** a fixed spin quantum number.
   The `(6,13)` free-SA calculation has `L² = 89.9987..89.9999` and
   `S² = 12` in `vv.json`: this is approximately **⁷M** (`L=9`, `S=3`),
   not target **⁵L** (`L²=72`, `S²=6`).  The `(5,1)` active sector fixes
   `M_S=2` and admits both `S=2` and `S=3`.
2. The free state average uses the **lowest 17 energy roots**
   (`NROOTS=2*8+1`) and does not project them onto one LS term. For
   `(6,13)` there can be **19 components** of a lower ⁷M term. The
   algorithm may average only part of that different multiplet.
3. Changing `plain` → `@r1` → `m` does not merely enlarge CAS: it changes
   the radial source and sometimes the reference orbital basin. Compare
   only matched orbital/source/term families before drawing convergence
   conclusions.
4. The largest share of the *absolute* SC-NEVPT2 correction in the
   `(4,12)m` baseline is associated with perturber classes containing
   an **inactive-shell hole**. This does not imply a unique physical
   static/dynamic decomposition; see the companion protocol.
5. Two population-reading defects, a ranking defect, and generator
   presentation issues have been addressed conservatively in the supplied
   changes. **No state-selection algorithm or scientific data have been
   rewritten** without PySCF-based verification.

## 1. Reproducibility and work performed

### 1.1 Inspected sources

| Source | Inspection focus | Finding / follow-up |
|---|---|---|
| `vv/cases.py` | CAS vocabulary, initial windows, `NROOTS`, sectors, gates, `m` base cache | Exact LS not selected; `(6,13)` sector `(5,1)`; `m` is a converged-orbital family |
| `vv/windows.py` | Orthogonality, closure, `lm_basis`, 7s handling, MO construction | Sphere-closure checks exist; `pair_mo`/`s_column` rely on dominant AO labels; add cross-check against projectors |
| `vv/symmetry.py` | Metric D2h projectors and per-irrep purification | Metric projector formulation sound in intent; stress-test rank-deficient/zero-norm cases |
| `vv/routes.py` | CI readout, solver routing, term seeding, tracking, orbital/CI coupling | `assert_consistent` tests an expectation-value match, not eigenvector residual; `free_sa` is root-index based |
| `vv/pricing.py` | NEVPT2 policy, active occupation data, class pricing | AO/MO population fix in callers; PySCF global occupancy-threshold mutation poses concurrency/reentrancy risk |
| `vv/table.py` | Row-schema, provenance, generated V&V table | Major `===` and minor `---` separators now distinguish method vs family/route; source of truth remains `vv.json` |
| `vv/reference.py` | Trusted SCF checkpoint, D2h wrapper, anchors | Missing checkpoints block exact U14e rerun; loaded-rung identity check is not a full file hash |
| `vv/channels.py` | HF virtual character selection and radial channel construction | Fixed virtual indices and l-purity thresholds are reference-specific; validate after a rung/basis update |
| `vv/channel_map.py` | Band-character diagnostics | Optional `weights` multiply then normalize per orbital, so scale cancels; misleading/ineffective argument (not used by U14e driver) |
| `vv/meters.py` | Many-electron L²/S² expectations | Correct conceptual diagnostic; invariance depends on orbital and model-space closure |
| `vv/verdict.py` | Check/note ledger and exit status | Notes-only runs deliberately have no green verdict; appropriate if documented |
| `u14e_vv_ladder.py` | Route execution, gates, NEVPT2, rows, multiprocessing | **CONFIRMED** AO density indexed by active MO column in `s_pair` gate; repaired |
| `u14e_vv_screen.py` | Channel tests, default/as-solved pricing | **CONFIRMED** globally sorted NO occupation tail passed off as appended-channel populations; repaired |
| `u14e_vv_variants.py` | Channel combinatorics, records, E_SA ranking | **CONFIRMED** nonconverged variants influenced `best` baseline; repaired; resume records lack base/parameters fingerprint |
| `u14e_vv_orchestration.py` | Sequential legs and failure reporting | Coordinates legs; verification depends on underlying gated legs and unavailable checkpoints |
| `u14e_vv_uhf.py` | Spin contamination, reference row | UHF contamination includes proper occupied-alpha/beta overlap; spin-break comparison uses separate reference class |
| `probe_u14e_mom.py` | MOM occupancy probes | Research diagnostic, not directly part of `VV.md` row policy |
| `probe_u14e_series.py` | Seeded density/series provenance | Research diagnostic; no production rewrite recommended |
| `probe_u14e_spectrum.py` | Radial conditioning and orbital character | Research diagnostic; still dependent on reference checkpoint and basis conventions |
| `vv.json`, `VV.md` | Published row/term/energy values | 94 records in the snapshot; mixed pricing and state conventions must be explicit |
| `src/atomterm/perturb.py` | Eight class names, energy/norm interface | Class energy/norm output supports desired analysis; individual class energies are partition-dependent |
| `src/atomterm/casscf.py`, `src/atomterm/windows.py` | Constrained optimization and radial mask API | Need new true spherical/radial parameter tying before claiming strict SO(3) invariance |
| `tests/unit/test_u14e_vv_*.py` | Existing contracts and regression coverage | Added narrow regressions for occupation semantics, family separators, and convergence-aware ranking |
| `summarize_historical_classes.py` and corresponding test | Historical class logs | Added PySCF-free parser that validates all eight class sums for both NEVPT2 pricing policies and exports class/group CSVs |

**Execution limitation:** `python -m compileall` passes on the reviewed
Python tree. PySCF is **not installed** in this environment, and the archive
has no `elements/U14e/rungs/rohf.chk`; the full ROHF/CASCI/CASSCF/NEVPT2
pipeline and chemistry-dependent tests could not run here. `vv.json` and logs
are historical evidence, **not an independent numerical reproduction**.

**Actual offline tests:** 22 test cases passed: the V&V table contracts
and historical NEVPT2-class parser tests. Because the project-wide
`tests/conftest.py` imports PySCF, this subset was executed with
`pytest --noconftest` and a temporary in-process shim for only
`vv.reference.rohf_energy`; the production chemistry adapter was *not*
replaced or exercised. Compile checks passed, and local Markdown links
were checked. `pytest -m fast` and all PySCF-dependent tests remain
**NOT EXECUTED**, not passing.

### 1.2 Scientific constants and conventions to preserve

- The U ECP removes 78 core electrons. The retained model has **14 electrons**.
- The ⁵L target has `S=2`, `L=8`, `S²=6`, and `L²=72`; one fixed `M_S=2`
  block contains 17 `M_L` components for an unsplit term.
- ⁷M has `S=3`, `L=9`, `S²=12`, `L²=90`, and **19** `M_L` components.
- `plain` windows come from as-built shell/key recipes; `@r1` from
  density-block radial sources; `m` starts from the free SA `(4,12)@r1`
  **converged** active block, not the as-built CASCI window.
- `m+s` appends an **unoccupied 8s-like channel** to four-electron CAS;
  `(6,13)` releases the **occupied 7s pair** into the active space.
- `pinned` refers to **D2h component symmetry**, not exact total `L`.
- Table `free`/`radial` E_method is the first root, but `pinned` SA E_method
  is a component mean; route-to-route delta comparisons therefore require care.
- The table's `radial` NEVPT2 was priced with the active space **as solved**;
  the other routes use PySCF's natural-orbital canonicalization policy.

### 1.3 Independently validated historical class sums (offline)

The new standard-library script `scripts/u14e/summarize_historical_classes.py`
parses **archived**, not freshly computed, NEVPT2 class contributions from
`logs/probe_u14e_e2_radials.log`. It validates the eight class energies
against the recorded totals for each source and both pricing conventions.

| Historical window | With inactive hole, default (mEh) | Without inactive hole, default (mEh) | E2 total, default (mEh) | E2 total, as-solved (mEh) |
|---|---:|---:|---:|---:|
| `base` | -334.2978 | -8.4205 | -342.7183 | -342.7183 |
| `7p` | -335.1110 | -8.0499 | -343.1608 | -343.8545 |
| `7d` | -309.7679 | -7.7310 | -317.4988 | -317.4988 |
| `5f` | -325.3045 | -5.0541 | -330.3586 | -330.3586 |

The `7p` policy change alone shifts E2 by **-0.6937 mEh**. Other
expansions shift the inactive-hole group by tens of mEh. The class
pattern supports a perturbative-space analysis, **not** a unique static/
dynamic or orbital-shell correlation-energy decomposition.

Run the offline audit from repository root with:

```bash
python scripts/u14e/summarize_historical_classes.py \
  --log logs/probe_u14e_e2_radials.log \
  --csv /tmp/u14e_classes.csv --summary-csv /tmp/u14e_groups.csv
```

## 2. Confirmed findings, evidence, and severity

### P0 — incorrect electronic state being averaged in CAS(6,13)

**Evidence:** `vv/cases.py` defines `TERM=(8,"u")`, `NROOTS=17`, and
`(6,13)` active electrons `(5,1)`. `vv/routes.py:free_sa` applies uniform
weights to the `nroots` **lowest** states, with no `L²/S²` filtering.
`vv.json` row `sa-casscf|free@pur|(6,13)` has `L²=89.9987..89.9999`,
`S²=12`; pinned `(6,13)` has `L²=71.9989..89.9987`, `S²=12`.

**Interpretation:** these are not valid measurements of the target ⁵L
SA-CASSCF energy. The free result is approximately ⁷M, and the pinned
ensemble mixes orbital angular momentum sectors within a fixed wrong-spin
sector. A 17-state selection applied to a 19-state multiplet is also not a
rotationally complete ensemble. **Do not relabel or delete these observations**:
mark them as alternative-term / diagnostic rows.

**Independent retained probe:** `logs/probe_u14e_terms_6_13_terms.log` shows
that `(6,13)m` (a distinct initial orbital space) starts with roots 0–18
approximately ⁷M, `n_f=3,n_d=2,n_s=1`, and the following 17 roots of ⁵L.
Some **seeded** ⁵L attempts subsequently end at the ⁷M energy or on an
incomplete level. This is strong evidence for root tracking and actual
configuration competition, not only an `L²` printing error.

**Action:** build a term-selective, spin-adapted SA driver and an independent
post-optimization cold-spectrum certificate. Allow explicit **excited-term**
optimization when a different LS term lies below the desired ⁵L.

### P0 — avoid classifying total NEVPT2 correction as 'the dynamic energy'

**Evidence:** `README.md` in the archived version and
`logs/probe_u14e_e2_radials.log` report `(4,12)m`,
`E^(2)≈−342.7 mEh`; roughly `−334.3 mEh` comes from classes with an
inactive hole, and `Sr+Srs≈−8.4 mEh` from classes without an inactive
hole. These are **six versus two classes of external configurations**,
not a partition of the exact many-electron correlation energy into unique
physical mechanisms.

**Action:** keep `E_CAS−E_ROHF` as **variational shift** (not `E_static`),
name the perturbative contribution **external E2**, and add class-level and
term-differential reporting under both orbital-partition policies.

### P1 — AO versus MO density indexing: fixed

**File:** `u14e_vv_ladder.py`, `case.s_pair` check.

Original code indexed `mc.make_rdm1()` with the active-MO index produced by
`s_column(space.active, mol)`. PySCF's `mc.make_rdm1()` is an **AO-basis**
density. The index was therefore not the occupation of the s active orbital.
It could silently pass/fail the `7s²` acceptance test incorrectly.

**Implemented:** new `vv.pricing.orbital_populations(state)` computes the
diagonal of the active spin-summed 1-RDM in the **as-solved active MO order**.
The ladder gate now uses this value. This does **not** alter CI, CASSCF or E2.

**Acceptance:** an explicit two-electron/two-orbital CI test demonstrates
`orbital_populations=[0,2]` while sorted natural occupations are `[2,0]`.
Repeat `s_pair` with the original trusted `(6,13)@r1` checkpoint.

### P1 — sorted natural occupations mislabeled as channel populations: fixed

**File:** `u14e_vv_screen.py`.

The original screen used `r["occ"][-k:]` for the newly appended `k`
channels. `r["occ"]` was sorted eigenvalues of the whole active 1-RDM,
not values mapped to appended MO columns. Consequently channel occupancy
claims were not justified by the measured object.

**Implemented:** report `r["orbital_pops"][n0:]` and label them **as-solved
MO occupations**. The globally sorted natural spectrum is retained as a
separate diagnostic. **Re-run and correct prior channel interpretations**;
there is no evidence that the underlying energies were wrong.

### P1 — nonconverged candidates could define the size minimum: fixed

**File:** `u14e_vv_variants.py`, `_rankable` / `_note`.

Previously `_rankable` accepted a row satisfying term and configuration
checks even if `conv` ended in `*`; the `best` baseline used those rows,
while `_note` later explicitly refused to label those rows minimal.
Thus a cycle-capped lower-energy candidate could distort the reported
ranking of otherwise converged candidates.

**Implemented:** `_rankable` now rejects cycle-capped and nonfinite-energy
entries; regressions exercise both cases. For scientific comparability,
future record schemas should store explicit convergence booleans, not
infer status only from display text.

### P1 — electronic-state validation is not equivalent to an energy expectation

**File:** `vv/routes.py:assert_consistent`.

The current test checks `|<Ψ|H|Ψ>−E_CAS|`. It is valuable for catching
unmatched CI/orbital pairs, but **does not prove** `(H−E)Ψ=0`.
For example, an excited-state mixture can have the correct expectation
energy and a nonzero eigenvector residual.

**Design change:** add a CI-residual norm from the same PySCF active
Hamiltonian and explicit first-order CI convergence diagnostic. Avoid a
costly dense Hamiltonian construction in production; validate the matrix-free
implementation against exact small-CAS diagonalization first. Keep current
orthogonality and energy tests as separate gates.

### P1 — radial mask controls composition, not necessarily full SO(3)

**Files:** `vv/routes.py:radial_sa`, `vv/windows.py:lm_basis`,
`src/atomterm/windows.py:mask_radial_rotations`.

Rotations are currently permitted **within each `(l,m)` sector**. This
prevents changes of angular *character*, but independent radial mixing
matrices for different `m` are not, by themselves, a spherical tensor
transformation. A full-SO(3) scalar radial orbital optimization should tie
the radial transformation parameters **across all `m` for each `l`**.

**Design change:** derive a common radial rotation parameterization per
multiplet, enforce identical transformations across angular partners,
check active and inactive projectors commute with all angular generators,
verify root degeneracy and zero commutators after each macro step. Do not
claim the current route fails in every case; the existing measured closed
examples are often highly accurate.

### P1 — default vs as-solved NEVPT2 are scientifically different policies

**Files:** `vv/pricing.py`, `vv/routes.py`, `u14e_vv_ladder.py`.

The natural-orbital canonicalization prelude can place active orbitals
with occupation below `FRAC_OCC_THRESHOLD` into a common ordering with
external virtuals. The reported active *partition* can change although the
CAS reference energy does not. `partition_as_solved()` temporarily writes
the module-global `_pyscf_casci.FRAC_OCC_THRESHOLD=0.0` and restores it.

**Risk:** this context manager is not thread-safe/reentrant in a shared
Python interpreter. The present multiprocessing workers are separate
processes, which reduces that risk but does not make the API safe for
arbitrary shared use. Also, a correction difference of tens of mEh in a
near-empty-channel comparison may be a pricing convention effect rather
than an independent physical energy gain.

**Action:** record threshold and both prices on the **same State**, use
isolated workers for policy changes, test canonicalization and class sums
against `mrpt.NEVPT(...).kernel()` for each policy, and report a
`partition_changed` flag instead of silently comparing unlike routes.

### P2 — two presentation levels in VV.md: fixed

**Files:** `vv/table.py` (generator) and `VV.md` (generated artifact).

Before this change only `===` split top-level method blocks. Now `===`
separates method classes and `---` separates **route or window-source
family** boundaries inside a class. A generated line is ten uniform cells;
no computed result is changed and the store contains no separator rows.
The markdown table has intentionally not been split into multiple tables,
which would make the direct method scan less convenient.

**Data-design follow-up:** add a small provenance/quality sidecar JSON or
separate compact QA table rather than expanding VV.md to 20 columns. Include
term ID, selected-root set, state-average weights, partition policy,
`resorted`, closure, convergence, confidence, and reference identifier.

### P2 — other risks to test, not yet edited

- **Variant resume collisions.** `u14e_vv_variants.py:read_records()` keys by
  `(stage,name)` and `--from` skips those names. Different `--base`, channel
  definitions, PySCF versions, spin targets, or thresholds can reuse the
  same name. Store a run fingerprint (input hash, base, window, route,
  pricing policy, checkpoint hash, version) and refuse cross-fingerprint
  resume rather than silently skipping.
- **Spectral `added` metric.** `u14e_vv_variants.py:_added()` is the maximum
  among the *lowest k globally sorted natural occupations*, not the
  population of the appended channel. It has been documented accurately;
  use the already calculated `nadd` / state-specific block density for
  channel assignments. Remove or rename `added` in a versioned schema.
- **MO character heuristics.** `vv/windows.py:pair_mo`, `s_column`, and
  `vv/channels.py` use dominant AO labels / fixed virtual-column numbers.
  They can be unstable when several radial functions of the same `l` mix.
  Add S-metric projector weights, overlap tracking against a reference
  orbital family, and a refusal on ambiguous candidates.
- **Unbounded dense solve.** `vv/routes.py:FULL_DIM=20000` may trigger
  memory-intensive dense matrices/eigendecompositions. Estimate memory
  before choosing dense mode; offer configurable caps and symmetry-blocked
  alternatives. Track *how many* roots were genuinely converged in a
  Davidson fallback.
- **Cached initial base.** `vv/cases.py:_BASE` keyed by `id(sub)` makes
  accidental reuse difficult to diagnose in long-running/incremental
  sessions. Key by a provenance/geometry/basis/reference fingerprint or
  scope the cache to an explicit run object.
- **Band weights argument.** `vv/channel_map.py:band_population` multiplies
  each orbital's band weights by a scalar `weights[i]` and then normalizes
  within the same orbital, mathematically canceling that scalar. Clarify
  whether the API intends conditional band fractions or occupancy-weighted
  populations; add a test, then change the formula/API accordingly.
- **Shell-population meaning.** A diagonal block of the active 1-RDM gives
  a meaningful block electron count only if the block membership is
  tracked under the orbital optimization. For free CASSCF use projectors
  on fixed atomic `l`/radial spans rather than assuming block indices
  retain their initial meaning.
- **Tests for near-degeneracy and term identity.** Add synthetic two-level
  avoided-crossing tests, a 17-vs-19-root failure case, and an exact
  `L²/S²` test under unitary changes within degenerate multiplets.
- **Trusted checkpoints.** `load_reference()` checks electron count, spin
  and AO count, but an AO-compatible basis/ECP change can evade those three
  scalars. Store and verify hashes of ECP, basis, one-/two-electron input,
  PySCF version and checkpoint when publishing reproducible claims.

## 3. Re-evaluation of the energy evidence

All quantities below come from **saved `vv.json`**, not a fresh run.
Use only rows with a comparable LS term and pricing policy.

The `sa-casscf|radial@pur` family relative to `(4,12)m` (mEh):

| Window | ΔE_CAS/first-root | ΔE2 | Δ(E_CAS+E2) |
|---|---:|---:|---:|
| `(4,13)m+s` | 0.000 | +0.029 | +0.029 |
| `(4,15)m+p` | −0.648 | −1.136 | −1.785 |
| `(4,17)m+d` | −1.932 | +25.219 | +23.287 |
| `(4,19)m+f` | −5.933 | +12.360 | +6.427 |
| `(4,24)m+f+d` | −11.085 | +30.636 | +19.551 |

The CAS shift is variational **within the well-matched protocol**;
its gain is not exclusively static correlation. Total-energy changes of
20–30 mEh are **not a flat convergence plateau**, especially when near-empty
radial functions change perturbation classes. Check paired pricing policies
first. The CASCI `plain` / `@r1` start data (e.g. roughly +923 vs +149 mEh
above ROHF in some rows) confirm that the radial starting space is a major
factor even at nominally identical `(4,12)` sizes.

A single-root free CASSCF family has multiple `50*` cycle-capped rows,
with substantial deviations from `L²=72`. Do not use these as physical
convergence data for the target ⁵L state.

## 4. Ordered implementation and experiment plan

### Phase A — reproducibility & safe repairs (first PR)

1. Start a clean branch; record Python, PySCF, NumPy, BLAS versions and the
   hash of each trusted rung used. Recover `rohf.chk` from the actual
   campaign environment or regenerate under a **new provenance label**.
2. Apply the population fixes, ranking guard, and table-generator dividers
   (included here). Run `python -m compileall -q scripts/u14e src` and
   `pytest -m fast` in the proper PySCF environment.
3. Run focused regressions for orbital populations, `s_pair`, `screen`,
   variants ranking, and generated table text. Compare new and historical
   logs; annotate corrected diagnostic cells without overwriting raw logs.
4. Re-render `VV.md` **only** from the unchanged `vv.json` using
   `vv.table.render_table()` (or its existing writer). Ensure rerender is
   idempotent and produces both separator levels.
5. Provide an env/fixture provenance manifest and enforce a clear failure
   when a required checkpoint is unavailable.

**Acceptance:** no scientific energy values changed by metadata fixes;
all originally passing fast tests pass; the new regressions pass; table
rows match `vv.json` one-to-one; no cycle-capped variant can be `MINIMAL`.

### Phase B — enforce the targeted ⁵L manifold (second PR)

1. Build CASCI spectra for `(4,12)m`, `(6,13)m`, `(6,13)@r1`, and
   `(6,13)` as-built on **frozen, explicitly identified orbital sets**.
   Include at least the first 19+17 levels/roots where accessible.
2. Diagnose every root by energy, `L²`, `S²`, `n_f/n_d/n_s` and a
   configuration-family signature. Require strict consistency with the
   chosen spin-free Hamiltonian.
3. Add a term-selective spin-pure solver or `fix_spin_`-controlled
   prototype (validated for actual spin purity; a penalty alone is not
   exact spin symmetry). Verify ⁵L survives with 17 complete components.
4. Seed the ⁵L manifold using a spectral/overlap **subspace** selection,
   not ordinal root indices. Verify the converged manifold by a wider,
   independent cold CASCI spectrum; label it *excited* if ⁷M is lower.
5. Record whether the requested term remains a complete eigenmanifold,
   rather than turning a failed convergence into a different term's row.

**Acceptance:** all 17 components have `S²=6`, `L²=72` within explicitly
benchmarked numerical tolerances; the multiplet is complete; `7s`/`6d`/`5f`
populations make sense; a fresh spectrum confirms the intended state.

### Phase C — rigorous radial invariance and CI residuals (third PR)

1. Create a radial-rotation parameterization shared across all `m` for a
   given `l`, and test its spherical tensor property analytically on
   synthetic AO shells. Reuse the production constrained CASSCF API.
2. Verify `[P,Lz]`, `[P,Lx]`, `[P,Ly]` and/or the equivalent exact closure
   tests for both core and active projectors at start, during convergence,
   and final readout. Preserve compatibility with complex orbital cases.
3. Compute `||(H−E)Ψ||` matrix-free using the same projected integrals,
   with a small-CAS dense-reference test. Keep `|<H>−E_CAS|` separately.
4. Verify that CI vectors are expressed on the orbitals actually used for
   every NEVPT2 evaluation, including state-averaged/pinned readouts.

**Acceptance:** synthetic exactly spherical cases have machine-scale
commutators and term splittings; intentionally m-unequal rotations are
rejected; CI residuals pass/fail on known eigenvectors/mixtures.

### Phase D — partition-controlled correlation analysis (fourth PR)

Implement [CORRELATION_ANALYSIS.md](CORRELATION_ANALYSIS.md) as a small
script/data pipeline, ideally `scripts/u14e/u14e_correlation.py`, with
one immutable record per `(reference, space, term, root, pricing policy)`.

1. On the *same* converged state, evaluate E2 under both default and
   as-solved policies. Log `FRAC_OCC_THRESHOLD`, natural occupations,
   `resorted`, orbital mapping, and total/class consistency.
2. Extract **all eight** class energies and norms. Sum them back to E2;
   verify against PySCF's kernel under matching conventions.
3. Aggregate by inactive-hole vs no-inactive-hole class, but label this
   a **perturber-space partition**, never `E_static/E_dynamic`.
4. For nested active spaces at matched reference/term/orbitals, log
   changes of E_CAS, E2, class energy, class norm, and total. Run an
   inactive-correlation on/off sensitivity study without conflating
   inactive CAS occupations with frozen PT2 electrons.
5. Include state-differential `ΔE2` and term splittings, not just
   absolute energies. Optionally add occupation/entropy and mutual
   information from a sufficiently broad pilot wavefunction.

**Acceptance:** class sums reproduce each E2 within a declared tolerance;
zero missing classes; plotted 'plateaus' carry matching term and partition
metadata; unsupported statements about exact correlation percentages are
refused by report validation.

### Phase E — documentation, release, and downstream agent handoff

1. Keep root `README.md` concise and link the technical records.
2. Keep `VV.md` generated, add a small one-paragraph explanation in
   `scripts/u14e/README.md`, and keep `vv.json` immutable until a
   scientifically validated rerun.
3. Archive the actual command line, program versions, seed, convergence
   flag, CAS construction, term identities, and checkpoint hash in every
   new result. Separate exploratory probes from production rows.
4. Generate a machine-readable and a compact human-readable correlation
   report; use separate tables for root identities and class breakdowns.
5. Hand the remaining work to the agent according to
   [AGENT_TASK.md](AGENT_TASK.md), with one PR per phase and a concise
   before/after numerical report.

## 5. How to decide whether a change is scientific rather than cosmetic

A scientifically improved method must (i) preserve or correctly label the
**same physical term**, (ii) use an explicitly stated orbital/active/inactive
partition, (iii) pass independent convergence and symmetry controls,
(iv) yield stable, interpretable observables under **controlled** CAS and
radial-source changes, and (v) reproduce its PT2 class sums. A smaller E2,
a lower CAS energy, or a more attractive table row is insufficient alone.

## 6. High-value reference files

- `scripts/u14e/VV.md`, `scripts/u14e/vv.json`: canonical published rows.
- `logs/probe_u14e_terms_6_13_terms.log`: ⁷M/⁵L competition, orbital-family
  populations and root-tracking outcomes.
- `logs/probe_u14e_e2_radials.log`: class redistribution under radial
  extensions in the constrained route.
- `logs/probe_u14e_pt2_autopsy.log` and `logs/probe_u14e_pt2_blowup.log`:
  previous numerical PT2 integrity diagnostics.
- `logs/u14e_vv_variants.log`: within-size constrained-window comparisons.
- `src/atomterm/perturb.py`: authoritative class names and definitions.
- `tests/unit/test_u14e_vv_*`: existing and added regression contracts.

**Not claimed:** this review does not prove that the ⁷M state is the true
physical ground state of uranium, nor does it quantify an intrinsic fraction
of static versus dynamic correlation. Both claims would require further
methodological and physical validation (including spin-orbit effects for U).
