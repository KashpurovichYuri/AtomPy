# Ticket 47 — The ground term's parent held: a spin-held constrained route

## Goal

The atom's ground term measured at its own orbital optimum. The
term-resolved (6,13) left the ⁵L° parent (5f³6d7s²) without one: the
radial-constrained state average tracks the window's LOWEST roots, and
the parent's seeds slid into the lower septet from every start (map
F13). The wave's deliverable -- the static and the NEVPT2 ordering of
⁵L° against ⁷M° at their OWN optima -- needs the parent held.

THE RULE TO BUILD: a term that is not the lowest of its window can be
held by its SPIN. The state average is solved with a spin penalty on
the other spins; H and S² commute, so the held vectors are eigenstates
of the plain Hamiltonian too -- the state is born on a PLAIN object
and the birth certificate proves it. No `src/` edit: the route lives in
`scripts/u14e/vv/routes.py`.

## Status

APPROVED in content by the user (2026-11-30); NOT STARTED -- it waits
for the user's go after the 2026-11-30 compaction. One session: ~2 h
of edits and pins, ~25 min of detached compute.

## Steps

1. **The route**: `radial_sa(sub, space, term, nroots, budget=BUDGET,
   level=0, strict=True, spin=None)`.
   - `spin = S` holds the term's spin; refuse unless `term[1]` is
     S(S+1).
   - The solver is PySCF's `fci.addons.fix_spin(solver, shift, ss)`:
     a drop-in class overriding `contract_2e`. Its branch: the LINEAR
     form `(S² - ss)` when `ss < sz(sz+1) + 0.1` (sz = |na - nb|/2),
     else the quadratic. State the condition as the rule in the
     docstring: the linear form is right only where every other spin the
     sector holds sits ABOVE the target (a (5,1) sector: S = 2 held
     above S = 3; a (1,1) sector: S = 0 above S = 1) -- a lower spin
     would be pushed DOWN.
   - It arrives through `mc_opts={"fcisolver": held, ...}`: the driver
     setattr's `mc_opts` onto the mc object right after construction,
     before `state_average_` (verify the attribute survives the
     in-place class change).
   - The readout is solved with the same held solver (`_readout` gains
     an optional `fcisolver=None`; default = today's behaviour), then
     the states are REBOUND onto a plain CASCI object carrying the held
     vectors and energies; `assert_consistent` at birth must pass.
     NEVPT2 prices the plain object only -- a penalized solver must
     never reach the pricer (it would shift perturbers of other spin).
   - The trap check becomes spin-aware: "below" counts only roots of
     the term's spin (|⟨S²⟩ - S(S+1)| <= SEED_DEV); the certificate
     adds `foreign_below` = (count, gap in mEh) of the other-spin roots
     under the tracked level. Strict: no same-spin root below -- select
     the lowest `nroots` same-spin roots and deepen the cold solve
     until all are present. `spin=None` keeps today's behaviour
     untouched (the existing pins stand).
   - Docstrings in lockstep (module, function, `Solution`).

2. **Carbon pins** (`tests/unit/test_u14e_vv_routes.py`, fast tier). A
   new fixture: the 2p window in sector (1,1) -- 9 determinants; ³P
   (3 roots) is the ground, ¹D (5 roots, (6.0, 0.0)) and ¹S above.
   - the hold: ¹D with `spin=0` under `strict=True` passes; every
     state reads (6, 0); the ensemble equals the frozen ¹D level's
     energy within `TRAP_TOL`; `foreign_below` names the triplet.
   - plainness: each held state's `energy_expectation` equals its
     `e_cas`; its solver is not a `SpinPenaltyFCISolver`; both pricing
     adapters agree (the band of `test_the_pricing_adapters_agree`).
   - the refusal: `spin=0` with the triplet's term.
   - nothing to hold: in sector (2,0) (S = 1 only) `spin=1` reproduces
     `spin=None`'s ensemble.

3. **Parity in the meters** (`scripts/u14e/vv/meters.py`): a separate
   `Meters.parity(ci)` -- ⟨parity⟩ by the diagonal rule the library
   states for l-pure windows (the product of the occupied orbitals'
   signs, (-1)^l per column). The dense `operators.parity_operator` is
   a dim² double loop: never at 16731 determinants. Pin it on carbon
   against the dense operator on the `d_window` fixture (p odd, d even:
   both signs present). `Meters.of` keeps its shape (its consumers
   compare (L², S²) tuples).

4. **The probe**: a `held` section in
   `scripts/probes/probe_u14e_terms_6_13.py`, one detached run:
   - first the four-electron base `(4,12)m` with `spin=2` (sector
     (4,0): nothing to hold) -- it must reproduce the table's row;
   - the parent (term (72, 6), 17 roots, `spin=2`, non-strict) from
     three windows -- `(6,13)m`, ⁷M°'s own, the even ⁵L (5f²6d²7s²)'s
     -- the last two restarted through the active block on a built
     core (the probe's `restart`);
   - per run: ensemble, closure, spread, the tracked roots' meters,
     electrons per l, parity, `foreign_below`; then every complete
     level of the parent's own window priced (root 0, as solved) with
     its parity; the level listings carry parity.
   - Log `logs/probe_u14e_terms_6_13_held.log`, committed.

5. **The ECP's provenance**: one line in the map -- the publication of
   `data/u_stuttgart_rlc_ecp78.txt`, what it was adjusted to, its
   stated accuracy (a lookup; "not found" is a finding).

6. **Records**: an F13 addendum (the parent's own optimum, static and
     E(2), against ⁷M°'s) and the README bullet updated; commit short;
   push.

## Acceptance

- Fast tier green: 378 + the new pins.
- The base row reproduced by the held route.
- Every held run: all tracked roots (72, 6) with parity -1; closure
  <= 1e-5; `foreign_below` names ⁷M°.
- The deliverable stated with its caveats: statically the parent lies
  X mEh above/below ⁷M° at their own optima, Y with E(2) -- read with
  (i) E(2) follows the orbitals (the same term moves 23-42 mEh between
  windows), (ii) the model's term separations carry ~10 mEh (⁵K°
  against ⁵L°), (iii) the ⁷M° centroid is a Landé extrapolation.
- The quasi-Newton step uses the penalized CI response: it may slow
  convergence; the stationary point is the plain gradient's zero. A run
  that hits the budget is disclosed by its conv cell, never hidden.

## Declined here (recorded)

- A same-spin hold (⁵K° above ⁵L°): the declared SECOND step -- an L²
  penalty in the same class pattern (a transition-RDM contraction with
  `operators.l2_operator_parts`), its own ticket once this lands; it
  calibrates the method against ⁵K°'s complete experimental centroid.
- A restart helper, a closure-preserving radial mask (the rule is to
  declare the term's 2L+1 components), overlap-following: nothing to
  learn this wave.
- A (6,N) family beside [5f, 6d, 7s]: PLAN ONLY (the user's decision);
  a second ECP as a control experiment: not now.

## Facts the implementer needs

- PySCF hands the SA macro loop ONE averaged `e_cas`; per-root energies
  come from `routes.cas_hamiltonian`.
- `mc.mo_coeff` after a kernel is the CANONICAL set: a constrained
  solution restarts through its active block on a built core
  (`ActiveSpace.on()` + `lm_basis` refuses it).
- The callback's macro end: wrap `mc.rotate_mo` (called once per macro
  cycle, right before it).
- Sectors are (l, m): the radial mask mixes each m's radial on its own
  -- closed only for a complete-term ensemble.
- At 16731 determinants: exact solve 32-36 s; meters ~0.2 s per root
  and 30-60 s per build; the optimizer 15-39 s per term; overhead ~4
  min per term.
- From-scratch runs are draw-dependent; the committed logs are the
  record.
- Launch (PID capture) from the repo root with no leading `cd &&`:
  `TMPDIR=/tmp/opencode PYSCF_TMPDIR=/tmp/opencode OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32 setsid nohup ~/miniconda3/envs/pyscf/bin/python scripts/probes/probe_u14e_terms_6_13.py --sections held > logs/probe_u14e_terms_6_13_held.log 2>&1 < /dev/null & echo $! > scripts/probes/_terms.pid.tmp`
  -- wait with `kill -0 $PID`, never `pgrep -f`; one run at a time;
  remove the pid file after.
- Keys (F13 has them all): ⁷M° own optimum -70.147 mEh, E(2) -283.2;
  the parent frozen -51.32 / -49.18 / -36.65; NIST spin-free centroids
  ⁵L° 8395, ⁵K° 8148, ⁷M° 14262 cm⁻¹ (Landé); 1 mEh = 219.47 cm⁻¹.
