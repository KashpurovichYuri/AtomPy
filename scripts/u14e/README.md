# U14e: the terms, the CAS ladder, and what is clear

U14e is the 14-electron ECP model of uranium: a scalar-relativistic
ECP with 78 core electrons and an uncontracted Dyall basis (s, p, d,
f).  The valence configuration is 5f³6d7s², the ground term ⁵L°
(L = 8, S = 2, odd).  The six-electron window [5f, 6d, 7s] also holds
⁷M° of 5f³6d²7s and the even-parity terms of 5f²6d²7s².  A fixed M_S
sector or a D2h irrep does not make an LS term: the free 17-root state
average on CAS(6,13) follows ⁷M°, not ⁵L°.

## Start here

| to read | where |
|---|---|
| every route on every window | [VV.md](VV.md), rendered from [vv.json](vv.json) |
| the terms at their own optima, the E(2) classes | [TERM_CORRELATION.md](TERM_CORRELATION.md) (and `.csv`), rendered from [term_correlation.json](term_correlation.json); each readout convention its own column (root 0 / term mean) |
| how the E(2) classes differ between the terms; the 7s probability bound | [CORRELATION_AUDIT.md](CORRELATION_AUDIT.md) (and `NEVPT_CLASS_DELTAS.csv`), rendered offline by `correlation_audit.py` from the same store |
| the measured record | `wayfinder/map.md` F9–F17; the logs under `logs/` |
| the external review of 2026-12-01 | [REVIEW_AND_PLAN.md](REVIEW_AND_PLAN.md), [CORRELATION_ANALYSIS.md](CORRELATION_ANALYSIS.md), [AGENT_TASK.md](AGENT_TASK.md) -- the second pass, behind status banners |

```bash
pytest -m fast                                                   # the gate
python scripts/u14e/u14e_vv_ladder.py --routes casci,sa           # the table's one writer (VV.md)
python scripts/u14e/u14e_vv_variants.py --summary --from logs/u14e_vv_variants.log
python scripts/probes/probe_u14e_terms_6_13.py --sections spectrum|held|tied
python scripts/u14e/u14e_correlation.py --tie     # the term-resolved read: the canonical store, its records certified before they are written
python scripts/u14e/u14e_correlation.py --tie --states 5Lo@6-13 --output-prefix <stem>   # a probe: <stem>.json/.md/.csv, never the canonical files
python scripts/u14e/u14e_correlation.py --render  # the tables from the store;  --certify re-meters the dumped wavefunctions (no calculation)
python scripts/u14e/correlation_audit.py --write  # the offline class audit (no PySCF)
python scripts/u14e/summarize_historical_classes.py --log logs/probe_u14e_e2_radials.log
```

The baseline of every dE is the trusted ROHF rung
(`elements/U14e/rungs/rohf.chk`, gitignored).  Missing rungs block the
reproduction of the routes from a fresh clone.

## Row labels

| label | construction or treatment |
|---|---|
| `plain` (`(4,12)`, …) | the shells' own AO columns on the purified core |
| `@r1` | density-block radial source (a different start from `plain`) |
| `m` | the converged `(4,12)@r1` active block; `(4,N)m+<channels>` adds named virtual radials |
| `(6,13)m` | the base beside the reference's 7s pair: six electrons in [5f, 6d, 7s]; the tag names the tracked term |
| `free@pur` | PySCF-direct on the purified core |
| `pinned@pur` | one wfnsym-pinned solver per D2h component (D2h is not exact L) |
| `radial@pur` | the composition-constrained state average on the minimal family |
| `held@pur` | the term-resolved constrained state average: the term keyed (L², S², parity) on m-tied radials, the spin held where a lower state of another spin exists (void for the septet) |
| `**` | averages 17 of ⁷M°'s 19 components: not a term energy |
| `†` | m-tied radials: the window is rotation-closed by construction |

A free or constrained row carries root 0 and its E(2); a pinned row the
component mean.  The free and pinned rows carry PySCF's NEVPT2
partition, the constrained ones the window as solved; on the states of
the term-resolved read the two coincide.

## Names

`E_CAS` is the energy of a certified state and `E2` the SC-NEVPT2
correction for a state and a partition.  Neither is a static or a
dynamic correlation energy.  The eight Koopmans classes split by
perturber topology (with or without a hole in the inactive space): a
partition of the perturber space, not of a physical energy.  A term is
certified by ⟨L̂²⟩, ⟨Ŝ²⟩, their variances and the parity; (L², S²) alone
conflate ⁵L° with the even 5L.

## The CAS ladder: what enters decides E(2)'s response

The same term ⁵L°, constrained state averages, against `(4,12)m`
(mEh; E(2) with the window as solved):

| what enters the CAS beside [5f, 6d] | sizes | ΔE_CAS | ΔE2 | Δtotal |
|---|---|---:|---:|---:|
| an empty s radial | 13–14 | 0.000 | +0.03 | +0.03 |
| an empty p radial | 15–16 | −0.648 | −1.1 | −1.8 |
| an empty d radial | 17–18 | −1.932 | +25.2 | +23.3 |
| the compact 5f radial | 19–21 | −5.93 | +12.4 … +12.9 | +6.4 … +7.0 |
| 5f + p | 22–23 | −6.66 | +14.5 … +15.3 | +7.9 … +8.6 |
| 5f + d | 24–26 | −11.09 | +30.6 … +31.3 | +19.6 … +20.2 |
| the occupied 7s² pair | (6,13) | −11.042 | +8.342 | −2.700 |

E_CAS falls steadily with N (it is variational); E(2) does not follow
N.  Its response is set by what enters:

- **An occupied pair (the last row).** The 7s² correlation leaves the
  inactive-hole classes (−37.8 mEh): 11.0 become E_CAS, 29.4 return as
  valence→virtual E(2).  In eV: −0.3005, +0.2270, −0.0735.
- **Empty radials (the rows above).** Statically almost spectators,
  they move E(2) two to four times their static gain, and the totals
  get worse with size.  An empty active orbital moves E(2) between
  Koopmans classes (map F12), so these totals do not measure
  convergence.  The p radial is the exception that improves both.

## The two terms of the six-electron window

At their own optima, m-tied windows (mEh / eV against ROHF):

| term | configuration | E_CAS | E2 | total |
|---|---|---:|---:|---:|
| ⁵L° | 5f³6d7s² (7s: 1.82 electrons; the leading configuration's weight is 0.846 in the probe's cold spectrum, map F15 -- a configuration weight, not yet a measured 7s sector probability) | −52.936 / −1.4405 | −334.398 / −9.0994 | −387.334 / −10.5399 |
| ⁷M° | 5f³6d²7s (six parallel electrons) | −70.147 / −1.9088 | −283.257 / −7.7078 | −353.404 / −9.6166 |
| ⁵L° − ⁷M° | | +17.211 / +0.468 | −51.141 / −1.392 | −33.930 / −0.923 |

The totals of this table are the archived convention (root-0 E_CAS plus
the term-mean E2); the root-0 totals differ by at most 0.012 mEh.
CAS puts the septet 0.47 eV below; with E(2) the parent is 0.92 eV
below.  Experiment: ⁷M° 0.73 eV above the ground term (26.7 mEh, the
centroid by the Landé rule).  The difference sits in the classes that
involve the valence electrons (Sr −13.7, Sir −14.9, Si −7.8 mEh for
the parent); the two core–core classes are the same for both terms.

## What is clear and what is not (2026-12-01)

**Clear, measured**

- The parent ⁵L° at CAS(6,13) is pure and reproducible: −52.936 mEh
  from four runs agreeing to 1.4e‑7 Eh, 17 components, parity −1,
  variances ≤ 1e‑5.  Releasing 7s² changes the term itself (11.0 mEh
  of E_CAS inside the same term); the slide into ⁷M° is another state.
- The archived wavefunctions re-meter through the term gate (map F17,
  `logs/u14e_certify.log`): 4 of 4 states clean, every reading the
  store carries reproduced to its printed digits.  A state is now
  certified before it is dumped or recorded, and a subset of the
  states never writes the canonical store.
- The ⁵L°–⁷M° order is decided by the external correlation.  Frozen in
  each of three windows the E2 difference between them is −34 to
  −50 mEh, against static differences of −14 to +4 mEh (17 mEh the own
  optima): the reversal can be read without optimizing the parent.  A
  closed 7s² pair against six parallel electrons is the structural
  reason.
- The per-(l, m) radial mask leaves a closure defect of 1e‑5…4e‑4 and
  splits the term by 1e‑3 mEh; the m-tied radials close the window to
  4e‑13 at the same energy to 2e‑8 Eh.
- E(2) has a floor of 0.1 mEh between near-identical windows.

**Not clear**

- The parent's Sr class, −15.9 mEh against 2.2 for the septet: not
  explained.  An l-resolved breakdown of Sr and Sir is the next check.
- The ⁷M° gap overshoots experiment by 7 mEh, while the ⁵K° gap (one
  configuration) comes within 0.7 mEh (−0.4 against −1.1, frozen).  The
  error seems to lie between configurations, where second order treats
  the 7s²6d¹ against 7s¹6d² balance.
- Convergence is one step.  The frozen 6s²6p⁶ core carries 88–97 % of
  E(2); a (6,N) family is not built and ⁵K° has no own optimum.  The
  model is spin-free: fine structure and second-order spin–orbit shifts
  of the centroids are outside it.
