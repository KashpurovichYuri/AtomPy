# AtomTerm

**AtomTerm** is a research codebase for atomic LS-term analysis built on
[PySCF](https://pyscf.org/). It constructs and tests rotation-closed active
spaces, runs ROHF → CASCI / CASSCF / state-averaged CASSCF, and evaluates
strongly contracted NEVPT2 corrections. Its main purpose is **diagnosing
which physical state was actually computed**, rather than assuming that a
particular root index or molecular point-group symmetry identifies an
atomic term.

## Quick start

Use a Python environment with NumPy and a compatible PySCF installed. The
archived U14e term-correlation run used PySCF **2.13.1**; reproducibility of
those numerical results requires the same Hamiltonian, basis/ECP, trusted
ROHF checkpoint, and run settings.

```bash
# From the repository root
python -m compileall -q src scripts
pytest -m fast                      # needs PySCF, even for test collection
python scripts/run.py C            # small-atom example

# No PySCF or ROHF checkpoint needed: audit stored uranium data
python scripts/u14e/correlation_audit.py --write
python -m unittest discover -s tests/offline -v
```

The `pyproject.toml` configures imports for pytest (`src` and
`scripts/u14e`). Command-line entry points take care of their own imports.

## How to read results

| Layer | What it establishes | Where |
|---|---|---|
| Reference / windows | Core partition, orbital source, closure of the angular-momentum span | `src/atomterm/{reference,core,windows,basis}.py` |
| Term identification | Per-root \(L^2\), \(S^2\), parity, multiplet completeness and eigenvector checks | `src/atomterm/{operators,angular,casscf}.py`, `scripts/u14e/vv/` |
| Perturbation | Eight SC-NEVPT2 perturber classes, their energies and norms | `src/atomterm/perturb.py` |
| Experiments | Generated measurements, reproducibility constraints and logs | `elements/`, `scripts/u14e/`, `logs/` |

A full \((2L+1)\)-component multiplet must be identified **after** orbital
optimization. Fixing \(M_S\) or a `D2h` irrep alone does not ensure a specific
\((L,S)\). A valid active space must also respect the relevant rotation
closure; constraining the *type* of orbitals is not the same as proving a
term is pure.

## Research entry points

- **[U14e study](scripts/u14e/README.md):** 5f/6d/7s configurations, the
  \(^{5}L^o\) and \(^{7}M^o\) terms, and the 7s-pair question.
- **[U14e correlation audit](scripts/u14e/CORRELATION_AUDIT.md):** an
  independently regenerated, *offline* check of the stored class sums,
  differential energies and 7s probability bounds.
- **[U14e review and next steps](scripts/u14e/REVIEW_AND_PLAN.md):**
  confirmed code issues, engineering trade-offs, numerical tests and the
  smallest useful follow-up calculations.
- **[U14e agent instructions](scripts/u14e/AGENT_TASK.md):** ordered,
  verifiable tasks; distinguishes checks possible now from computations
  requiring a checkpoint and PySCF.
- **[Verification table](scripts/u14e/VV.md)** and
  **[term-correlation table](scripts/u14e/TERM_CORRELATION.md)** are
  generated views; `vv.json` and `term_correlation.json` are their
  historical source records.

Examples for C, Si, Sc and Ti are under `elements/` (the per-atom methods
tables: `elements/<Atom>/TABLE.md`). The method, the reading keys of those
tables and the measured peculiarities are in [`METHOD.md`](METHOD.md) —
the code's docstrings cite its sections. The working agreement for
contributors is `AGENTS.md`; the experimental history, archived decisions
and open questions are in `wayfinder/` (`wayfinder/map.md` is the navigator).

## Interpretation and limitations

`E_CAS − E_ROHF` is **not** a uniquely defined static-correlation energy.
NEVPT2's `E^(2)` is **not** a uniquely defined dynamic-correlation energy.
Their division depends on the active/inactive/virtual orbital partition and
reference state. Class labels denote **perturber-space topology**, not an
unambiguous assignment to a physical atomic shell.

The uranium study uses a **spin-free, scalar-relativistic ECP**. Its LS-term
centroids must not be presented as complete spin-orbit-resolved uranium
spectra. Stored quantum-chemical results are historical unless explicitly
reported as newly reproduced.
