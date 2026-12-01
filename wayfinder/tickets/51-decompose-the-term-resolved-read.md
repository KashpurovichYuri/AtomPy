# Ticket 51 — Decompose the term-resolved read

## Goal

`scripts/u14e/u14e_correlation.py` is one file of 1593 lines (798 of
code): the provenance, the targets, the term gate, the runs, the record,
the comparisons, the renders, the certified rerun's question, the
store's validation and the command line.  Decompose it into modules
with one reason each and refactor it accurately -- verifying afterwards
that each module is clear and that every function carries its contract
(Parameters / Returns / Raises: `AGENTS.md`, Refactor 1).

## Status: AFTER THE EXPERIMENTS OF TICKET 50 (the user's order,
2026-12-01: "decompose the code and refactor it accurately later")

## Candidate seams (a proposal, to be confirmed at the design survey)

- Reusable beyond the read, at the `vv` level: the term gate
  (`TermRefused`, `identity_refusals`, `state_refusals`, `refusals`,
  `term_readings`, `require_certified_term`) and the dump and re-load
  of a solved state (`review_path`, `dump`, `load_review`).
- The read's own: provenance and targets; the run (`Run`, `solve`,
  `frozen_levels`, `price`, `record`); the comparisons; the renders;
  the reproduction; the validation; the command line.

## Verification

A behaviour-preserving refactor proves it (`AGENTS.md`, Verification
6): the fast tier stays green with the same invariants (the test file's
names unchanged); a carbon run published before and after the refactor
renders byte-identical store and tables (`tests/unit/
test_u14e_correlation.py::published` is the substrate); the design
survey then applies the `codebase-design` vocabulary (module /
interface / depth / seam, the deletion test).
