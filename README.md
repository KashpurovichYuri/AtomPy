# AtomTerm

Atomic term-symbol analysis on top of [PySCF](https://pyscf.org): the
pipeline runs ROHF → CASCI/CASSCF/SA-CASSCF, then classifies every
state by **exact** angular-momentum operators (L̂z, L̂², Ŝz, Ŝ² built
as plain matrices in the Slater-determinant basis) and certifies
rotational-symmetry preservation by ‖[Ĥ, L̂z]‖_F and ‖[Ĥ, L̂²]‖_F.
Atoms covered: **C** (2p²), **Si** (3p²), **Sc** (3d¹4s²), **Ti**
(3d²4s²), the uncontracted twins **Sc-unc**/**Ti-unc**, and **U14e**
(f³d¹; ECP) — the uranium ground term's parent ⁵L certified at
machine-precision closure.

## Quick start

```bash
conda activate pyscf    # PySCF 2.13; bare shell: source <conda-root>/etc/profile.d/conda.sh first
pytest -m fast          # 378 tests, seconds — the per-commit gate's base
python scripts/run.py C # term tables -> elements/C/
python scripts/regen_cells.py Ti --method sa-casscf   # one slice of the methods grid
```

Run from the repo root — `pyproject.toml` preconfigures
`pythonpath = src`; no install step. Everything human-readable lands
committed in `elements/<Atom>/`.

## What it is

The exact Hamiltonian of an atom is SO(3) × SU(2) invariant, so every
term (2S+1)L is exactly (2L+1)(2S+1)-fold degenerate. A CAS run breaks
this in exactly two places, and the whole design answers them:

- **The folded core field.** CAS takes its core from a prior SCF and
  represents the omitted electrons by f_tu = h_tu +
  Σ_core[2(tu|ii) − (ti|iu)] — the folded part carries whatever
  symmetry the core density has. A polarized core makes Ĥ_CAS merely
  axial; the cure is a symmetric core field (`core.py`).
- **The window span.** The projected algebra closes iff the active
  space is rotation-closed ([P, L̂] = 0) — the condition is
  **m-completeness**, imposed by construction, never converged to
  (`windows.py`).

The discipline: every window is built core-orthogonal and
rotation-closed, and the commutators + ⟨L̂²⟩ *measure* the result —
construction and verification are separate instruments.

## Methods

| method | what it does | what it answers |
|---|---|---|
| **ROHF / UHF** (the reference) | character-forced occupations (S-projector weight on declared spans, never energy order), basin gate, cached trusted rungs | the anchor — ΔE's zero; the filling's honesty |
| **CASCI** | exact diagonalization of one M_S sector at frozen core + window | the pricing class — what PT2 sees as built |
| **CASSCF** | one root, orbitals free | the escape disclosure — a single root breaks symmetry by m-incompleteness |
| **SA-CASSCF** | the ensemble over the declared term's M_L set; the two-pass readout in the frozen window | the term — the rotationally scalar object; exact ⟨L̂²⟩ |

Three routes run the same methods: **free** (symmetry-blind; ⟨L̂²⟩
*measured* afterwards), **pinned** (the declared term's D2h
branching *constructed*: one `wfnsym` solver per component — the
frozen pinned CI reads term identity at 1e-13 and is the
term-identity certification instrument), and **constrained** (the
free state average under the radial mask: rotations only inside an
(l, member) sector, the core frozen — the window keeps its
composition). **PT2** (strongly contracted NEVPT2, via `pyscf.mrpt`)
adds the dynamic-correlation axis: per root, per Koopmans class.

## Core and window

**The core** is N chemical shell pairs (declared, never guessed from
labels). Three frozen fields are compared: `raw` (the SCF's density —
the anisotropy detector), `avg` (its l = 0 part), `frac` (a separate
average-of-configuration SCF); two substrates: `pol` (the SCF's own
core span) and `pur` (the rebuilt rotation-closed span, machine
precision). Every window is built orthogonal to the core span.
Definitions and construction: `core.py`, `cells.py`.

**The window** is m-complete by construction. The radial sources:
the *incumbent* (the reference's occupied-span Gram), `@r<k>` (the head
configuration's density blocks, capture-maximizing), `@s<k>` (the
blocks averaged over a configuration series), and the *mixed source*
(a closed pair takes the reference's own MO, sector-projected; open
shells take density-block radials). The device per shell: the AO
chain → the density block → the generalized eigenproblem (block,
S_r⁻¹) → m-replication. Definitions and construction: `windows.py`
(`window_distilled`), `basis.py` (`series_window`, `metric_radials`).
The `MO`/`MOC` starts take the SCF columns directly — m-incomplete by
construction, kept as certified controls.

The prescription the record states: **per-channel sources by the
channel's character** — a closed pair takes the reference's own MO
(sector-projected); open shells take density-block radials rebuilt
m-replicated (a raw-ROHF MO span never rotation-closes).

## What we measure

- **Closure certificates** — ‖[P, L̂z]‖/‖[P, L̂⊥]‖ certify the window
  span; ‖[Ĥ, L̂z]‖/‖[Ĥ, L̂²]‖ certify the assembled treatment (the
  ψ-residual form past the dense-meter cap). Zero certifies; a value
  localizes the breaking.
- **Term identity** — ⟨L̂²⟩, ⟨Ŝ²⟩ per root; the multiplet splittings;
  the component spread (ptp).
- **Spin honesty** (UHF) — ⟨S²⟩ by the overlap formula + the
  corresponding-orbital pairing spectrum.
- **PT2** — per root, per Koopmans class (norm, energy), on
  certified solutions only; a class norm far from its peers is the
  meter of a mispriced object.
- **The invariance structure** — E and ⟨L̂²⟩ are orbital-gauge
  invariant (span/Casimir); ⟨L̂z⟩ is not, and E(2) is state-specific
  rather than an eigenvalue: compare it only between certified
  solutions of the same term (redraws of a closed term agree to
  ≤ 0.003 mEh; a quasi-degenerate manifold's root partition moves it
  far more). Compare energies at matched partitions.

The worked example (Ti, the 3d4s window; the full table:
`elements/Ti/TABLE.md`): the free CASSCF escapes the declared window
(⟨L²⟩ collapses to 0.05) while the SA restores the term (12.0029) —
the pipeline **certifies** the atomic ground term, not just labels it.

## Peculiarities (measured, generic)

- A raw core field splits multiplets axially; the averaged core cures
  at sub-mEh cost.
- A single-root CASSCF breaks symmetry by m-incompleteness — its
  converged windows can lose rotation closure entirely; the SA
  restores the term.
- The MO/MOC windows read ⟨L²⟩ ≈ 0 by construction — the controls
  that prove the disease.
- The optimizer can escape or swap window identity; the partition
  bookkeeping catches it.
- On quasi-degenerate manifolds the class partition is window- and
  core-sensitive — the window decides the frozen class; the ensemble
  decides the optimized one.
- An E(2) that dwarfs its neighbours is first an instrument suspect:
  price only a certified object — the orbitals and the CI vectors of
  one solve.  The class norms are the meter that catches it.
- The static/dynamic correlation trade converts *within* a window
  (the frozen → the optimized): the static gain rises while the E(2)
  remainder falls; across windows the E(2) is nearly constant while the
  static gain carries the window economics — the trade is not an
  across-window law. Where E(2) does move between windows, a
  near-empty active orbital is the cause (the bullet on it below). See
  the V&V record (`scripts/u14e/VV.md`).
- The free state average does not always keep a window's composition:
  on an f-block atom it turns an empty s or p channel into f (a d
  channel too when the window holds no second f radial) and splits the
  term by 0.4–1.3 mEh (on carbon it keeps compositions). The
  constrained route holds the composition.
- ⟨L̂²⟩ and ⟨Ŝ²⟩ cannot tell two configurations of one term apart: a
  frozen window's ground can be a different configuration than the
  atom's ground state. Gate the electrons per shell block.
- **A state average tracks the window's lowest roots.** Seeded on an
  excited term it holds that level only while no lower level of a
  neighbouring configuration lies within reach of the orbital step;
  then the lower term takes the roots (the run must report where the
  tracking ended and the electrons it ended with). An ensemble of an
  incomplete term is not rotation-invariant: its window loses closure
  and splits the term.
- A near-empty active orbital moves E(2), not the state: promoting a
  virtual into the window shifts its share of the core's correlation
  between Koopmans classes (Analysis). Rank windows by the
  state-averaged energy, never by NEVPT2 totals.
- A band-named shell is its dominant radial, not the whole shell; the
  core column names the core's shells when the noble guess would lie.

The uranium record carrying all of this measured and classified:
`scripts/u14e/VV.md` (the V&V family) and
`elements/U14e/TABLE.md` (the campaign methods table). The external
review of 2026-12-01 is kept under `scripts/u14e/` — `README.md` (the
routes and labels), `REVIEW_AND_PLAN.md`, `CORRELATION_ANALYSIS.md`
(the correlation records' naming discipline), `AGENT_TASK.md` — each
behind a status banner; what was verified is `wayfinder/map.md` F14.

Reading `scripts/u14e/VV.md` (its row store is `scripts/u14e/vv.json`;
a key outside the declared table is refused):

- **Method column** — `free@pur`: PySCF-direct, started on the
  purified core; `pinned@pur`: the wfnsym-pinned state average, started
  on the same core (PySCF's optimizer lets the core relax; every
  solution's certificate reads how far it moved); `radial@pur`: the
  constrained state average (the composition held, the core frozen).
  One optimizer class per block; inside a block the plain windows come
  first, then the `@r1` windows, then the minimal family `m`.
- **CAS column** — `m` marks the minimal family, `(4,N)m+<channels>`:
  the converged ground-term base [5f, 6d] plus the channels named
  (`s` an s virtual, `p` a p radial, `d` a second d radial, `f` a
  second f radial; `2s`, two s virtuals) — per active-space size the
  window with the lowest state-averaged energy in the variant sweep
  (`scripts/u14e/u14e_vv_variants.py`).
- **Rows** — every dE is against the ROHF row. A free or constrained
  row carries root 0; a pinned SA row carries the mean over the term's
  component blocks (the two conventions are not comparable
  root-to-root).
- **conv** — `<achieved |dE|>/<macro-cycle count>`; a trailing `*`
  marks a cycle-cap draw; `…/—` a CI solve (no iteration structure).
- **E(2)** — strongly contracted NEVPT2 on the row's own solution:
  the orbitals and the CI vectors of one solve. The free and pinned
  rows carry PySCF's partition (the production twin: an active natural
  orbital occupied below 1e-6 is priced together with the virtuals);
  the constrained rows carry the window as solved.
- **Dashes** in ⟨L²⟩, E(2) or E_tot — a cell withdrawn pending
  re-measurement; the row's other cells stand.
- **Rule rows and marks** — `===` separates method classes, `---` the
  plain / `@r1` / `m` window families inside a class (neither is
  data); `**` after ⟨L²⟩ marks a row averaging 17 of ⁷M°'s 19
  components — an incomplete term in a slightly anisotropic window, not
  a term energy (map F13).

What several rows measure, read from the sweep and the probes
(`wayfinder/map.md`, Issues, carries the measurements):

- **The frozen `casci` rows read the window as built**, which is not
  always the ground term's configuration. In `(4,12)@r1` it is the ⁵L
  term of 5f²6d² (2.0 electrons in f, 2.0 in d; +149 mEh; the other
  `@r1` four-electron windows share it); in `(4,12)`, `(4,15)` and
  `(4,16)` it is ⁵I. Every optimized four-electron window is 5f³6d¹.
  The minimal family's `casci` rows start from the ground term's own
  basin, and the ladder gates its configuration.
- **The free state average does not keep a composition on this atom.**
  Beside an f/d base it turns every empty s and p channel into f, and
  a d channel too when the window holds no second f radial (in the
  ladder's log the share of added columns keeping their l is 0.00 on
  the s, p and d windows; 0.64–0.88 for s/p channels beside a second f
  radial; 1.00 for f + d). Such SA rows are m-incomplete pieces of a
  second f shell, not p/s/d windows: not comparable at their nominal
  size. Certified on `(4,15)@r1` and on the minimal family;
  `(4,16)@r1` and the plain `(4,15)`/`(4,16)` SA rows carry the same
  signature — ⟨L̂²⟩ 71.37–71.97 instead of 72, the term split.
  The `radial@pur` rows hold the composition: 72.0000 on every root.
- **`@pur` names the start core.** The free and pinned optimizers let
  it relax (leak 1e-2 on the state-averaged rows, 8e-2 on the
  family's single-root rows). On the base, freezing it costs 0.064
  mEh of static energy and buys 1.02 mEh of E(2): 0.95 mEh better in
  the total.
- **The single-root `casscf` rows leave the term** (⟨L̂²⟩ 64.6–71.8
  on the minimal family, 71.3–71.9 on the other windows); on the
  minimal family they are capped at 50 macro cycles (`*`) and sit
  below both state averages in static energy — the broken root buys
  energy. They are the escape disclosure, not an optimization result.
- **The `(6,13)` rows track ⁷M° (5f³6d²7s), not the ⁵L° ground term.**
  The free 17-root state average passes through the ground term's
  manifold and flips to ⁷M° in its fourth macro cycle; it settles on
  17 of that term's 19 components in an anisotropic window, 0.7 mEh
  below the complete term's constrained optimum (−70.15 mEh), and the
  single-root row is a draw-dependent broken root. The term-resolved
  record (each term's own optimum, E(2) inside one window, what the
  tracking holds) is `wayfinder/map.md` F13; logs
  `logs/probe_u14e_terms_6_13_{terms,path,ground}.log`.
- **The ground term's parent has its own optimum** (map F15): ⁵L°
  held by its spin at CAS(6,13) (`vv.routes.radial_sa(spin=2)`, the
  term keyed with its parity) sits at −52.94 mEh from four agreeing
  runs — 15 % of the term is 7s→6d promoted (configuration weight
  0.846 on 5f³6d7s²) — while the ⁷M° the free optimizer slides into
  is a different state, 17.2 mEh lower statically; at the own optima
  NEVPT2 puts the parent 34 mEh below it.  A term is certified by
  ⟨L̂²⟩, ⟨Ŝ²⟩, their variances (the purity) and the parity; the
  m-tied radial parameterization (`tie=True`) closes the window
  exactly where the per-(l, m) mask leaves 1e-4.  The term-resolved
  correlation read under one NEVPT2 policy at a time:
  `elements/U14e/TERM_CORRELATION.md`.

## Analysis (PT2)

**Why E(2) is state-specific.** The variational energy is an
eigenvalue — identical for every gauge. E(2) is a functional of one
state's density matrices, and inside a degenerate term block which
state a root IS depends on the partition. Its invariance is a
measured property, never an assumption: redraws of a closed term
agree to ≤ 0.003 mEh.

**The invariance ledger.** Invariant: the block projector, E_CAS,
⟨L²⟩, ⟨S²⟩. Not invariant: ⟨Lz⟩, the density matrices, and E(2) per
root. Spin is safe by construction (the Dyall partition is
spin-free).

**Reading the ladder.** *R* = E(2) priced on a window against the
dynamic correction the optimized solution of the same span carries: a
window whose R dwarfs its neighbors is *fueling*; a ladder whose
corrected totals are flat has SATURATED. The class norms are the
honesty meter of the OBJECT, not of a gauge: an `Sr` norm (the class
with one virtual index) far above its peers means the CI vector was not solved in the orbitals it
is priced on — a certified solution reads ~0.004 there, a mispaired
one 14–15. Absolute eV values are basis-bound; ladder *differences*
are the usable signal. One exception: corrected totals do not rank
windows that differ by an empty active orbital (next paragraph).

**A frozen-core family: what E(2) measures.** With the 6s²6p⁶7s² shell
frozen and four valence electrons in [5f, 6d], E(2) is −342.7 mEh and
−334.3 of it (97.5%) sits in the six Koopmans classes whose perturbers
carry a core hole — the frozen shell's own and the core–valence
correlation. The valence shell's own correlation into the virtuals
(`Sr` + `Srs`) is −8.4 mEh. An E(2) column of this kind says little
about the valence shell's dynamic correlation.

**A near-empty active orbital moves E(2), not the state.** A second
radial set beside the base holds 0.002–0.005 electrons, yet E(2)
rises by 25 mEh (a second d radial) or 12 mEh (a second f radial)
against a static gain of 1.9 or 5.9 mEh. The classes show the cause
(`logs/probe_u14e_e2_radials.log`: root 0 of the constrained state
average, mEh, each window priced as solved):

| class | indices (i, j: core; r, s: virtual) | base | + a p radial | + a 2nd d radial | + a 2nd f radial |
|---|---|---|---|---|---|
| `Sr` | r | −2.20 | −1.92 | −4.47 | −3.86 |
| `Si` | i | −24.97 | −39.59 | −50.49 | −27.59 |
| `Sijrs` | ijrs | −75.86 | −44.51 | −41.81 | −71.52 |
| `Sijr` | ijr | −84.20 | −81.50 | −54.53 | −85.05 |
| `Srsi` | rsi | −55.24 | −37.55 | −32.57 | −33.23 |
| `Srs` | rs | −6.22 | −6.14 | −3.26 | −1.20 |
| `Sij` | ij | −46.37 | −75.94 | −91.31 | −48.72 |
| `Sir` | ir | −47.67 | −56.71 | −39.05 | −59.19 |
| **sum** | | **−342.72** | **−343.85** | **−317.50** | **−330.36** |

With a second d radial the classes with a virtual index lose 98 mEh in
sum (`Sijrs` +34.0, `Sijr` +29.7, `Srsi` +22.7, `Sir` +8.6, `Srs`
+3.0) and those without gain 73 (`Sij` −44.9, `Si` −25.5, `Sr` −2.3):
the core's coupling to the orbitals the window just adopted moves from
the virtual-target Σ functions to the active-target ones, whose
denominators differ. The summed class norms barely move (1.32 → 1.31)
— the perturbers are redistributed, not lost. Consequences:

- NEVPT2 totals cannot rank windows that differ by an empty active
  orbital; the state-averaged energy can — it is the comparator that
  chose the minimal family.
- PySCF's prelude adds an effect of the same kind: a natural orbital
  occupied below 1e-6 is priced as a virtual (the p radial reads
  −343.2 mEh there, −343.9 as solved).
- Valence → virtual correlation turns static as a radial is adopted:
  `Srs` reads −6.2 mEh on the base, −3.3 beside a second d radial,
  −1.2 beside a second f radial — sizes consistent with the static
  gains (1.9 and 5.9 mEh).

Read off the table's constrained rows (totals against the base): a p
radial −1.8 mEh, a second d radial +23.3, a second f radial +6.4,
both +19.6 — against static gains of 0.6, 1.9, 5.9 and 11.1 mEh. The
static column is the family's ranking; the total column is the
partition's.

**E(2) follows the orbitals, not only the state.** The same term
priced in two closed windows of one composition moved by 40 mEh while
its static energy moved the other way, and the corrected totals still
differed by 5–14 mEh between the windows (map F13). Compare E(2)
between terms inside one window; read corrected-total differences of
that size as orbital noise, and a sign that every window agrees on as
the result.

## Files and regeneration

| Module | Owns |
|---|---|
| `system` | validation — one atom at the origin, spherical basis |
| `angular` | one-electron L̂ AO matrices — two independent constructions |
| `detbasis` / `secondquant` | many-body matrices over determinants — elementwise twins |
| `operators` | operator assembly, the closure certificates, both PySCF convention boundaries |
| `reference` / `casscf` | the engines — gated SCF; the one optimizer driver with masks |
| `windows` / `core` | window construction + the kind vocabulary; the purified core substrate |
| `natural` | NO mathematics |
| `stages` | the one analysis pass per finished stage — the source of every number |
| `scans` | frozen-landscape measurements — deterministic |
| `analysis` | term labels, configuration summaries, report rendering |
| `cases` / `cells` | the declaration (`CaseSpec` → `run_case`); the cell addressing layer |

Everything human-readable lives in `elements/<Atom>/`: `TABLE.md` +
`TABLE.csv`, `report.md/json` (term tables), `cells.json/md` (the
treatment grid), plus frozen one-shot artifacts. New atom = new element
file, not README growth. Regeneration: term tables — `scripts/run.py`;
cells — `scripts/regen_cells.py`; the methods table —
`scripts/build_methods_tables.py`; scans — `scripts/radial_scan.py`.
The U14e V&V family — the library `scripts/u14e/vv` (the reference
substrate, the active spaces, the routes, the pricing, the table; each
module's docstring owns its contract), its legs
`scripts/u14e/u14e_vv_ladder.py` (the table's one writer: every case
of the CAS ladder through the free trio, the pinned SA and — on the
minimal family — the constrained SA; `--jobs J` computes the cases in
parallel while one process writes) and
`u14e_vv_uhf.py` (the reference rows), the driver
`u14e_vv_orchestration.py`, the HF-virtual channel screen
`u14e_vv_screen.py` and the window-variant sweep
`u14e_vv_variants.py` (print-only; the E(2) class probe beside it:
`scripts/probes/probe_u14e_e2_radials.py`); its table
`scripts/u14e/VV.md`.
The test suite is the executable documentation.

## Status and directions

C, Si, Sc, Ti, the uncontracted twins, and U14e delivered end-to-end;
the uranium ground term's parent ⁵L certified at machine-precision
closure, with the term-identity readout (the pinned CI) and the V&V
family re-deriving every number standalone. For its frozen-core (4,N)
family the minimal window of every size 12–26 is located and in the
V&V table: only a channel's l matters (7p = 8p, 7d = 8d, 5f = 6f in
the state-averaged energy to 1e-8 Eh) and an s virtual never moves
the energy. Its (6,13) term balance (map F13): the static picture ranks
the s→d-promoted septet below the ground term's parent and NEVPT2
reverses it — the 7s² pair's correlation, which one s orbital in the
window cannot hold. Open physics: that pair (a (6,N) window family);
a NIST comparison round; inner core-pair valence. Forward: spin–orbit
(extends in place — Ĵ², Ĵz as determinant-basis matrices), transition
moments, g-factors, scalar relativity. Further atoms = element files +
data rows.
