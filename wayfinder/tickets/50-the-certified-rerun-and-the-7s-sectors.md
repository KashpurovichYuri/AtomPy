# Ticket 50 — The certified rerun, then the 7s occupation sectors

## Goal

Answer two questions of the focused review
(`scripts/u14e/REVIEW_AND_PLAN.md`, the operative spec), in order:

1. **The certified rerun** (the review's "Gate A"): is the archived
   term-resolved read reproducible and certifiable by committed code?
2. **The 7s occupation sectors** (its Phase B): is the departure from
   7s² in ⁵L° a single or a double promotion?

No CAS(6,N) ladder.

## Status: THE RERUN IS THE USER'S CALL

Stage A's checks, fixes and review are done (map F17, F18).  The rerun is
a calculation: about an hour single-process at the archived run's pace
(3815 s).

## Steps

1. **The certified rerun**, beside the canonical store, never over it:
   `OMP_NUM_THREADS=32 python scripts/u14e/u14e_correlation.py
   --output-prefix scripts/u14e/_certified_rerun.tmp |
   tee logs/u14e_certified_rerun.log`
   Each state passes the term gate before it is dumped (its dump goes
   beside the prefix; the archived wavefunctions stay under the rungs,
   with a dated copy beside them); a refusal is recorded as
   `_certified_rerun.tmp.refused.json` and the campaign stops.
2. **The question asked of it:**
   `python scripts/u14e/u14e_correlation.py --compare
   --output-prefix scripts/u14e/_certified_rerun.tmp`
   Per record: E_CAS to 1e-07 Eh, E(2) and the totals to the 0.1 mEh
   floor, the electrons per l to four digits; the eight classes
   reported.  The report (`_certified_rerun.tmp.compare.md`) goes to the
   user BEFORE anything is adopted (the user's decision of 2026-12-01).
3. **The 7s occupation sectors**, read-only on the certified dumps
   (`u14e_correlation.load_review`): `p0, p1, p2` of the active 7s
   orbital per component; verified by the 2-RDM (`p2 = <n_a n_b>`,
   `p1 + 2 p2 = n_7s`); the joint `P(N_5f, N_6d, N_7s)`, `Var(N_7s)`,
   `Cov(N_7s, N_6d)`; all 17 + 19 components.  The 7s orbital is
   identified in the as-solved m-tied MO basis with the S-metric
   cross-check of the s-pair selectors (the review's P2), never by a
   sorted natural-occupation list.  Synthetic CI tests for `s²`,
   `s¹a¹`, `a²`.

## Inputs

- `scripts/u14e/u14e_correlation.py` (the term gate, `--output-prefix`,
  `--compare`, `--certify`, `load_review`);
  `tests/unit/test_u14e_correlation.py`.
- The archived `scripts/u14e/term_correlation.json` (schema 1,
  immutable) and its wavefunctions `elements/U14e/rungs/review_*.chk`
  (gitignored; the dated copy `rungs/term_correlation_2026-12-01/`).
- `REVIEW_AND_PLAN.md` §1.3, §3 (Gate A, Gate B); `AGENT_TASK.md`
  Tasks 0–1.

## Verification

The rerun: every state certified -- the level verdict included, the one
clause the archived run never stored -- and every banded quantity of
every record within its band of the archived store.  The sectors: the
probabilities normalize, agree with the 1- and 2-RDM and across the
components; a `p2` outside the rigorous bound
(`max(0, n_s - 1) <= p2 <= n_s / 2`) is a bug, not physics.
