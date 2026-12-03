# Ticket 50 — The certified rerun and the 7s occupation sectors

## Goal

Answer two questions of the focused review
(`scripts/u14e/REVIEW_AND_PLAN.md`, the operative spec):

1. **The certified rerun** (the review's "Gate A"): is the archived
   term-resolved read reproducible and certifiable by committed code?
2. **The 7s occupation sectors** (its Phase B): is the departure from
   7s² in ⁵L° a single or a double promotion, and where does the
   promoted electron go?

No CAS(6,N) ladder.

## Status: BOTH ANSWERED (map F19); TWO DECISIONS ARE THE USER'S

- **The promotion of the rerun's store.** It reproduced the archived
  one and carries the level verdicts; it sits untracked under
  `scripts/u14e/_certified_rerun.tmp*` with its dumps, its comparison
  and its sectors pages.  Adopting it = renaming to the canonical
  names, re-rendering, committing; the archived store stays in git
  history.  Until then `--render` refuses the archived store.
- **The next experiment.** In the review's order: the fixed-orbital 7s²
  restriction (how much do the 7s-hole configurations lower the same
  term in the same orbitals?), then the Sr/Sir class difference.

## What was measured (the record: logs/u14e_certified_rerun*.log)

| question | answer |
|---|---|
| reproducible? | E_CAS to 1.8e-08 mEh, E(2) to 0.022 mEh, the electrons per l to 4e-08: 137 of 137 quantities within their band |
| certifiable? | four states certified before their dumps; the level verdict 0 for each |
| single or double? | p(7s²) 0.8464, p(7s¹) 0.1307, p(7s⁰) 0.0229: 85% single, 15% double |
| where does it go? | to 6d: 5f³6d²7s (0.1307) and 5f³6d³7s⁰ (0.0229); the 5f count stays three (7e-05) |
| the septet | p(7s¹) 0.999547, p(7s²) 0: as a maximal-spin state demands |

## Steps (as run)

1. **The certified rerun**, beside the canonical store:
   `OMP_NUM_THREADS=32 python scripts/u14e/u14e_correlation.py
   --output-prefix scripts/u14e/_certified_rerun.tmp`
   (2605 s; every state gated before its dump, the dumps beside the
   prefix).
2. **The question asked of it:**
   `python scripts/u14e/u14e_correlation.py --compare
   --output-prefix scripts/u14e/_certified_rerun.tmp` (exit 0), then
   `--certify --output-prefix …` (4 of 4 clean).
3. **The 7s occupation sectors**, read-only on the certified dumps:
   `python scripts/u14e/u14e_sectors.py --output-prefix
   scripts/u14e/_certified_rerun.tmp` (11 s; `<stem>.sectors.{md,json}`).

## Inputs

- `scripts/u14e/u14e_correlation.py` (`--output-prefix`, `--compare`,
  `--certify`), `scripts/u14e/u14e_sectors.py`,
  `scripts/u14e/vv/sectors.py`; their tests.
- The archived `scripts/u14e/term_correlation.json` (schema 1) and its
  wavefunctions under `elements/U14e/rungs/` (with the dated copy
  `term_correlation_2026-12-01/`).
- `REVIEW_AND_PLAN.md` §1.3, §3; `AGENT_TASK.md` Tasks 0–2.

## Verification (held)

The rerun: `--compare` exit 0; `--certify` 4 of 4 clean, the new dumps
equal to their store.  The sectors: three constructions reconciled to
1.1e-14; root 0's ⟨N₇s⟩ against the store's population to 1e-14 in three
symmetry classes; the rigorous bound; the dump → load round trip exact
(the carbon pin).
