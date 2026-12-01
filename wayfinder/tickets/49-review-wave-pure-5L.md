# Ticket 49 — The review wave: a pure ⁵L° held at CAS(6,13), then the matched correlation read

## Goal

The ground term ⁵L° (5f³6d7s²; L = 8, S = 2, ODD parity) at its own
orbital optimum in the six-electron window [5f, 6d, 7s] (CAS(6,13),
sector (5,1)), certified PURE and reproduced from more than one
start -- the answer to whether releasing the 7s² pair changes the
term's own structure or only lets the optimizer change state (map
F13, F14).  Then the SAME term's correlation read under one NEVPT2
policy at CAS(4,12)m and at CAS(6,13) (the user's order of
2026-11-30: stages 3-5; stages 1-2 are done, map F14).

THE RULE TO BUILD (ticket 47's core; no `src/` edit): a term that is
not the lowest of its window is held by its SPIN -- the state average
solved with a spin penalty on the other spins (PySCF's
`fci.addons.fix_spin`).  [H, S²] = 0, so the held vectors are
eigenstates of the plain Hamiltonian and the birth certificate
proves it.  A term is keyed by (<L²>, <S²>) and, where declared, by
PARITY: (L², S²) alone do not separate ⁵L° from the EVEN ⁵L of
5f²6d²7s² (F13 vi).

## Status

IN PROGRESS 2026-12-01: steps 1-4 landed (feb3ebc, c16a2ec; fast tier
395); the `spectrum` and `held` runs next, then step 5.

## Steps

1. **The meters** (`scripts/u14e/vv/meters.py`): `parity` (the
   diagonal rule on l-pure columns: the product of (−1)^l over the
   occupied columns; the dense `operators.parity_operator` is its
   carbon twin) and `purity` -- the variances of L² and of S²
   (‖Ow‖² − ⟨O⟩²; exactly 0 on a pure term component, a mixture's
   tell where the expectation alone can read the right value).

2. **The route**: `radial_sa(sub, space, term, nroots, budget=BUDGET,
   level=0, strict=True, spin=None)`.
   - `term` may be (L², S²) or (L², S², parity); the cold solves meter
     parity only for the three-key form.
   - `spin = S` holds the term's spin; refused unless `term[1]` is
     S(S+1).  The solver is `fci.addons.fix_spin(fci.direct_spin1(),
     shift, S(S+1))`: its LINEAR branch applies when S(S+1) <
     Ms(Ms+1) + 0.1 -- the (5,1) sector holds S = 2, 3 only, the
     linear form is exact there (every other spin sits ABOVE the
     target; a lower spin would be pushed DOWN).  It arrives through
     `mc_opts={"fcisolver": held}` (set before `state_average_`;
     the SA wrapper's class mix keeps `contract_2e`).
   - The readout runs with the held solver too (`_readout` gains
     `fcisolver=None`), then the states are REBOUND onto a plain
     CASCI object carrying the held vectors and energies
     (`assert_consistent` at birth = the plainness proof).  NEVPT2
     prices the plain object only.
   - The trap check is spin-aware: BELOW counts only roots of the
     term's own spin; the certificate adds `foreign_below` = (count,
     gap in mEh) of the other-spin roots under the tracked level.
     `spin=None` is today's behaviour (the existing pins stand).
   - Certificate additions: `parity` and `purity` of the tracked
     roots.

3. **Carbon pins** (`tests/unit/test_u14e_vv_routes.py`, fast tier;
   the 2p window in sector (1,1) -- 9 determinants: ³P (3 roots) is
   the ground, ¹D (5 roots, (6.0, 0.0)) and ¹S (1 root) above): the
   hold (¹D with `spin=0`, `strict=False` in the probe's form passes,
   every state reads (6, 0), the ensemble is the CONVERGED window's ¹D
   level -- variational against the start window's: 281 mEh lower on
   carbon, the constrained radial relaxation -- and `foreign_below`
   names the triplet (3, 57.398 mEh)); plainness (each held state's
   `energy_expectation` is its `e_cas`; its solver is no
   `SpinPenaltyFCISolver`; the pricing adapters agree); the
   refusal (`spin=0` on the triplet's term); nothing to hold (sector
   (2,0): `spin=1` reproduces `spin=None`); the parity meter against
   the dense operator on the `d_window` fixture; the purity of a pure
   component against a mixture.

4. **The probe** (`scripts/probes/probe_u14e_terms_6_13.py`, two new
   sections, each one detached run, each its own committed log):
   - `spectrum` -- the four start windows, frozen (cold dense solves
     of the whole sector): per level E, <L²>, <S²>, both variances,
     parity, the electrons per l, the spread, the count.  The
     independent cold spectrum (no warm start, no penalty); the
     committed `terms` log's levels re-obtained.
   - `held` -- the base `(4,12)m` with `spin=2` (nothing to hold:
     must reproduce the table's row); the parent ⁵L° (term
     (72, 6, −1), 17 roots, `spin=2`) from three windows: `(6,13)m`,
     ⁷M°'s own converged window and the even ⁵L's (the last two
     restarted through the active block on a built core); one repeat
     of the first (the run-to-run wobble).  Per run: ensemble,
     closure, spread, the tracked roots' meters and purity, parity,
     electrons per l, `foreign_below`; then every complete level of
     the parent's own window priced (root 0, as solved).

5. **Records**: an F13 addendum (the parent's own optimum, static
   and E(2), against ⁷M°'s), the README bullet, the next tickets
   (stage 4: the m-tied radial rotation and the matrix-free CI
   residual; stage 5: the matched correlation table).

## Acceptance

- Fast tier green (386 + the new pins).
- The base row reproduced by the held route.
- Every held run: all tracked roots (72, 6), parity −1, variances
  ≤ 1e-8, closure ≤ 1e-5; `foreign_below` names ⁷M°; the three starts
  agree on the ensemble to ~1e-8 Eh (one basin) -- or the basins are
  reported as what they are.
- The deliverable with its caveats: the parent's own optimum X mEh
  against ⁷M°'s (static), Y with E(2); E(2) follows the orbitals
  (the same term moves 23-42 mEh between windows); the model's term
  separations carry ~10 mEh; the ⁷M° centroid is a Landé
  extrapolation.
- A run that hits the budget is disclosed by its conv cell.

## Declined here (recorded)

- A same-spin hold (⁵K° above ⁵L°, or the even ⁵L): the declared
  SECOND step -- an L² penalty, its own ticket; not needed while the
  parent is the lowest quintet of every relevant window (the frozen
  spectra: ⁵K° sits 11 mEh above it in `(6,13)m`).
- A restart helper, overlap-following: nothing to learn this wave.

## Facts the implementer needs

- PySCF hands the SA macro loop ONE averaged `e_cas`; the penalty
  contributes exactly 0 to an S-pure root, so the ensemble is the
  plain energy.
- `constrained_casscf`'s roots pass re-solves the converged window
  with a PLAIN solver: for a held run its `energies` are the wrong
  roots -- the route reads `mo_coeff`, `ci`, `mc.e_tot`, the conv
  fields only.
- `mc.mo_coeff` after a kernel is the CANONICAL set: a constrained
  solution restarts through its active block on a built core.
- Sectors are (l, m): the radial mask mixes each m's radial on its
  own -- closed only for a complete-term ensemble.
- At 16731 determinants: exact solve 32-36 s; meters ~0.2 s per
  root, 30-60 s per build; the optimizer 15-39 s per term; overhead
  ~4 min per term.  Launch as in ticket 47's line (one run at a
  time; `kill -0 $PID`; never `pgrep -f`).
- Keys (F13): ⁷M° own optimum −70.147 mEh, E(2) −283.2; the parent
  frozen −51.32 (in `(6,13)m`, where ⁷M° is the frozen ground at
  −59.96) / −49.18 / −36.65; NIST spin-free centroids ⁵L° 8395, ⁵K°
  8148, ⁷M° 14262 cm⁻¹ (Landé); 1 mEh = 219.47 cm⁻¹.
