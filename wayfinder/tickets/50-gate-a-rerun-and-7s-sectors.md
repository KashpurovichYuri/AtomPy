# Ticket 50 — Gate A's rerun and Stage B: the 7s occupation sectors

## Goal

Close the focused review's Stage A (`scripts/u14e/REVIEW_AND_PLAN.md`,
the operative spec): rerun the term-resolved read under the term gate
and compare it with the archived store; then (Stage B) read the 7s
occupation sectors off the certified CI vectors.  No CAS(6,N) ladder.

## Status: WAITING FOR THE USER

Stage A's checks and code fixes are done (map F17).  What remains of
it is a calculation: the rerun, about an hour single-process at the
archived run's pace (3815 s).

## Steps

1. **Gate A -- the rerun, beside the canonical store, never over it:**
   `OMP_NUM_THREADS=32 python scripts/u14e/u14e_correlation.py --tie
   --output-prefix scripts/u14e/_gate_a.tmp | tee logs/u14e_gate_a.log`
   Every state passes the term gate before it is dumped; a refused
   state stops the run with its readings in the log.  Compare the
   schema-2 store with the archived one state by state -- the ensemble
   energies against F15's reproducibility (1.4e-08 Eh), E(2) against
   the 0.1 mEh floor -- and read each `level_tracked`.  It becomes the
   canonical store only on the user's word (the archived JSON stays in
   git history).
2. **Stage B -- the occupation sectors** of the active 7s orbital per
   component from the CI vectors (`u14e_correlation.load_review`):
   `p0, p1, p2`; verified independently by the 2-RDM (`p2 = <n_a n_b>`,
   `p1 + 2 p2 = n_7s`); the joint `P(N_5f, N_6d, N_7s)`, `Var(N_7s)`,
   `Cov(N_7s, N_6d)`; all 17 + 19 components; synthetic CI tests for
   `s²`, `s¹a¹`, `a²`.

## Inputs

- `scripts/u14e/u14e_correlation.py` (the term gate, `--output-prefix`,
  `--certify`, `load_review`); `tests/unit/test_u14e_correlation.py`.
- The archived `scripts/u14e/term_correlation.json` (schema 1,
  immutable) and `TERM_CORRELATION.md`.
- `REVIEW_AND_PLAN.md` §3: Gate A, Gate B; `AGENT_TASK.md` Tasks 0–1.

## Verification

Gate A: the rerun's store validates (`--render` refuses it otherwise)
and reproduces the archived identified terms within the declared
tolerances.  Gate B: the probabilities normalize, agree with the 1- and
2-RDM and across the components; a `p2` outside the rigorous bound
(`max(0, n_s - 1) <= p2 <= n_s / 2`) is a bug, not physics.
