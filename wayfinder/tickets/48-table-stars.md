# Ticket 48 — The table's `**`: an incomplete-term ensemble is not a term energy

## Goal

The two 17-root free rows (`sa-casscf (free@pur)` on `(6,13)` and
`(6,13)@r1`) average 17 of ⁷M°'s 19 components in a slightly anisotropic
window (map F13). Their ⟨L²⟩ cells read 89.9987..89.9999 as if for a
closed term. Mark those cells `**` with a one-line legend; the rows
stay (the user's decision: certified for what they measured).

## Status

Approved by the user (2026-11-30): mark with `**`, no recalculation.
NOT STARTED; ~35 lines, no calculation -- the table is rendered from
the store (`scripts/u14e/vv.json` -> `scripts/u14e/VV.md`).

## Steps

- `scripts/u14e/vv/table.py`: `Row` gains an optional footnote marker
  (`note: str = ""`). `from_json` fills the absent optional fields
  with their defaults BEFORE its schema check -- the committed records
  carry none, and the check refuses an asymmetric field set.
  `render_table` prints the marker right after the ⟨L²⟩ cell and, when
  any row carries one, a legend line at the table's end. An empty store
  still renders the header only (the existing pin).
- Mark the two rows through the store:
  `drop_row(replace(load_rows()[key], note="**"))` -- a merge and a
  re-render; an undeclared key is refused.
- Legend: "`**` -- the row averages 17 of ⁷M°'s 19 components: an
  incomplete term in a slightly anisotropic window, not a term energy
  (map F13)."
- README, "Reading `scripts/u14e/VV.md`": one line for `**`.
- Pins (`tests/unit/test_u14e_vv_table.py`): a noted row renders its
  marker and the legend; a store without notes renders no legend; a
  record without the field still loads.
- `VV.md` re-rendered and committed beside `vv.json`.

## Acceptance

Fast tier green; `VV.md` differs from its previous render only by the
two markers and the legend line (`git diff --stat` on the file).
