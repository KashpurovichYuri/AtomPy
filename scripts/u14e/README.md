# U14e: verification, active spaces, and term-resolved correlation

U14e is a **14-electron ECP model** of uranium. In the spin-free calculation,
the valence target is \(5f^3 6d^1 7s^2\), \(^{5}L\)
(\(S=2\), \(L=8\)). A fixed \((N_\alpha,N_\beta)\) or D2h symmetry does
**not** ensure this LS term. For instance, the `free@pur` SA `(6,13)` record
is approximately \(^{7}M\), not \(^{5}L\).

## Start here

1. Read [REVIEW_AND_PLAN.md](REVIEW_AND_PLAN.md) for reproducible findings,
   confirmed bugs, and an ordered remediation plan.
2. Read [CORRELATION_ANALYSIS.md](CORRELATION_ANALYSIS.md) before calling a
   difference of CASSCF energies "static correlation" or a NEVPT2 class
   "dynamic correlation".
3. Browse the generated [VV.md](VV.md); its source of truth is [vv.json](vv.json).
   `===` separates method classes and `---` separates window-source families
   or routes *within* a class. A separator is **not a data row**.
4. Use [AGENT_TASK.md](AGENT_TASK.md) to implement the outstanding work in
   stages with explicit acceptance criteria.

## What the row labels mean

| Label | Construction or treatment |
|---|---|
| `plain` (`(4,12)`, etc.) | As-built/visible or key windows on the purified core |
| `@r1` | Density-block radial-source family; different start from `plain` |
| `m` | Active block of a converged `(4,12)@r1` SA reference, extended with named virtual radial channels |
| `m+s` | Adds a virtual `8s`-like orbital to CAS(4,N); does **not** release occupied `7s²` |
| `(6,13)` | Makes occupied `7s` active along with `5f` and `6d`; sector `(5,1)` admits `S=3` as well as `S=2` |
| `free@pur` | Unpinned PySCF CI/orbital optimization on the purified core |
| `pinned@pur` | D2h-pinned component solvers; D2h is not exact `L` |
| `radial@pur` | Composition-constrained SA with term seeding/tracking, using as-solved NEVPT2 pricing |

**Table caveat:** the `free` rows use the first root for `E_method` and
`E(2)`; the `pinned` SA row reports a component mean. `radial` uses the
as-solved active-space partition for NEVPT2, whereas `free`/`pinned` follow
PySCF's default natural-orbital canonicalization. Cross-route corrected
totals therefore require a harmonized pricing policy and matched terms.

## Local entry points

```bash
# Source tree; use the validated PySCF environment and trusted checkpoints
pytest -m fast
python scripts/u14e/u14e_vv_ladder.py --cases '(4,12)@r1' --routes casci,sa
python scripts/u14e/u14e_vv_screen.py --base '(4,12)@r1' --channels 8s 7d
python scripts/u14e/u14e_vv_variants.py --summary --from logs/u14e_vv_variants.log
```

The writer is `u14e_vv_ladder.py` via `vv/table.py`: **edit `vv.json` only by
re-running validated calculations; edit `vv/table.py` for presentation;
regenerate `VV.md` from the row store**. The baseline is the trusted ROHF
energy. Missing `elements/U14e/rungs/*.chk` files prevent exact reproduction
of these routes from the distributed ZIP.

## Interpreting NEVPT2

On the baseline `(4,12)m`, a logged class decomposition gives about
`-342.7 mEh` in total, of which about `-334.3 mEh` belongs to classes with an
inactive-orbital hole. This indicates dominance of external correlation
associated with inactive-space electrons **within that chosen partition**;
it is not a uniquely measurable "97.5% dynamic correlation" fraction.

Do **not** confuse *inactive in CASSCF* with *frozen in NEVPT2*. Consult
[CORRELATION_ANALYSIS.md](CORRELATION_ANALYSIS.md) for definitions, class sums,
paired-partition controls, and the proposed term-resolved calculations.

## Offline historical-class audit

No checkpoint or PySCF installation is required to **parse (not recompute)**
archived NEVPT2 class contributions and validate their sums:

```bash
python scripts/u14e/summarize_historical_classes.py \
  --log logs/probe_u14e_e2_radials.log \
  --csv /tmp/u14e_classes.csv --summary-csv /tmp/u14e_groups.csv
```

The grouping (`with_inactive_hole` versus `no_inactive_hole`) is by
perturber-space topology, **not** by a unique static/dynamic energy division.
