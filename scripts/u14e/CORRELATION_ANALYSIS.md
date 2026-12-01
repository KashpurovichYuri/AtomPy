> **Status in this repository (2026-12-01).** Received with the external review (see `REVIEW_AND_PLAN.md`, status banner); a protocol, not a calculation. Its naming discipline (`E_reference`, `E_CAS`, `Delta_E_CAS_vs_reference`, `E2_external`) is the one the term-resolved correlation records follow.

# U14e: operational static/non-dynamic vs external correlation analysis

**Status:** proposed scientific protocol, not a completed calculation. The
numbers quoted below are historical saved results, not fresh PySCF outputs.

## The distinction that must remain explicit

**Static/non-dynamic correlation** means that more than one interacting
configuration is required already in a useful zeroth-order description,
e.g. when their coupling is comparable to their energy separation. It has no
unique numerical energy partition independent of representation and method.
**Dynamic correlation** often manifests as many weak external excitations,
whose individual CI amplitudes are small but collectively lower the energy.

CASSCF does **not** contain only static correlation, and NEVPT2 does **not**
contain only dynamic correlation. The practical CASSCF/SC-NEVPT2 partition
is between **CAS model space P** and the **external perturber space Q**.
Both may carry effects that we conventionally associate with either type.

Use these labels in all output:

- `E_reference`: ROHF/UHF or another explicitly specified comparator.
- `E_CAS`: energy of the **specified, certified state**.
- `Delta_E_CAS_vs_reference`: a *variational / orbital-relaxation / model-
  space shift*, **not** an estimate of static correlation energy.
- `E2_external`: the SC-NEVPT2 second-order correction for a specified
  reference and partition, **not** an observable total dynamic energy.
- `E_total = E_CAS + E2_external` and all interesting state splittings.

## 1. What the eight SC-NEVPT2 classes actually tell us

The project's class convention comes from `src/atomterm/perturb.py`:

| Class | Typical index structure | Hole in inactive space? |
|---|---|---|
| `Sr` | one external virtual `r` | No |
| `Si` | inactive `i` | Yes |
| `Sijrs` | two inactive `i,j`; two virtual `r,s` | Yes |
| `Sijr` | inactive `i,j`, virtual `r` | Yes |
| `Srsi` | inactive `i`, virtual `r,s` | Yes |
| `Srs` | virtual `r,s` | No |
| `Sij` | inactive `i,j` | Yes |
| `Sir` | inactive `i`, virtual `r` | Yes |

**Important:** these are internally contracted Dyall/NEVPT2 perturber
classes (classified by electron-number shifts), **not eight separate
physical forces** or an invariant partition by atomic shell. E2 for each
class depends on the active/inactive/virtual orbital partition and the
orbital/canonicalization convention. Some classes mix core–valence and
other electron-correlation effects. A positive/negative change in a class
is not an excitation probability; inspect class **norms** as well as
energy contributions and denominators.

From the archived baseline (`(4,12)m`, constrained SA root 0, *as-solved*
pricing), the approximate class decomposition is (mEh):

| Class | E2 (mEh) |
|---|---:|
| `Sr` | −2.20 |
| `Si` | −24.97 |
| `Sijrs` | −75.86 |
| `Sijr` | −84.20 |
| `Srsi` | −55.24 |
| `Srs` | −6.22 |
| `Sij` | −46.37 |
| `Sir` | −47.67 |
| **Total** | **≈−342.7** |

Therefore `Sr+Srs≈−8.4 mEh`; the other six classes sum to roughly
`−334.3 mEh` (≈97.5% in magnitude of this **E2 correction**).
This is useful evidence of substantial *external inactive-hole
correlation*; **it is not a claim that 97.5% of the physical correlation
of uranium is dynamic or belongs to the core**. The CASSCF reference has
inactive (doubly occupied) electrons; these electrons can still participate
in NEVPT2 unless explicitly frozen in that subsequent treatment.

## 2. Why E2 can shift when a nearly empty radial is promoted

When an orbital changes classification from external virtual to active,
(i) the classes of allowed perturbers change, (ii) zeroth-order Dyall
energies and Koopmans matrices change, (iii) active density matrices and
CI coefficients may change, and (iv) PySCF's natural-orbital canonicalization
can change which orbitals are priced as active in the first place.

Archived constrained SA observations (from `vv.json`) relative to `(4,12)m`:

| Expansion | ΔE_CAS (mEh) | ΔE2 (mEh) | ΔE_total (mEh) |
|---|---:|---:|---:|
| `m+s` | 0.000 | +0.029 | +0.029 |
| `m+p` | −0.648 | −1.136 | −1.785 |
| `m+d` | −1.932 | +25.219 | +23.287 |
| `m+f` | −5.933 | +12.360 | +6.427 |
| `m+f+d` | −11.085 | +30.636 | +19.551 |

The `m+d` and `m+f+d` totals do **not** constitute a stable plateau.
Before assigning a cause, compare the **same CI state** priced with default
and as-solved partitions and audit all eight class contributions. Also
inspect changes of state symmetry and the external-orbital dimension.

## 3. Required matched comparisons

**A. Fixed reference, fixed orbital set, changed CAS.** Keep basis,
ECP, scalar-relativistic Hamiltonian, occupied frozen/inactive shells,
and target term fixed. Promote one *declared* complete radial shell at a
time; do a **frozen CASCI** comparison first and only then optimize.
An expansion that also swaps radial sources or state identity is not a
clean measure of correlation recovered by more active orbitals.

**B. Fixed state and CAS, changed PT2 partition.** Evaluate both
`default` and `as_solved` policies on the identical state. Save the
occupation threshold, how many active naturals are repartitioned and their
orbital overlaps with the original active span. This estimates a **method
convention sensitivity**, not a physical excitation contribution.

**C. Fixed state, changed inactive correlation settings.** If the
NEVPT2 implementation supports a well-defined exclusion of selected
inactive electrons, make paired correlated-inactive vs excluded-inactive
runs. Name the excluded shells explicitly (e.g. `6s,6p`) and verify
that the resulting class totals follow the expected reduction. This is
an operational shell-correlation diagnostic, not an additive allocation
of unique shell energies unless a rigorous scheme is constructed.

**D. Same target term across methods.** Use individual `L²,S²`,
configuration/block occupations and whole-term completeness. Do not mix
⁵L and ⁷M. For SA models report both the per-root E2 corrections and their
term-average **and spread**; one sampled root can have gauge-dependent
behavior in an almost-degenerate manifold.

**E. State differences.** For two properly identified states I and J,

\[
\Delta E_{IJ}^{\mathrm{CAS+PT2}} =
(E_{I}^{\mathrm{CAS}}-E_{J}^{\mathrm{CAS}})
+(E_{I}^{(2)}-E_{J}^{(2)}).
\]

This differential correction is often more relevant to term spectroscopy
than the absolute E2 total. Report both ends of the difference and their
state/configuration identities.

## 4. Proposed machine-readable records

Use one record per `(run_hash, source, route, cas, term, state_id, policy)`:

```json
{
  "run_hash": "required-real-fingerprint",
  "reference_hash": "required-chk-hash",
  "hamiltonian": "spin-free ECP (full details in run manifest)",
  "cas": "(4,12)m",
  "route": "radial@pur",
  "term": {"L": 8, "S": 2},
  "root": 0,
  "state_electron_counts": {"5f": null, "6d": null, "7s": null},
  "l2": null,
  "s2": null,
  "converged": null,
  "partition_policy": "as_solved",
  "repartitioned_active_orbitals": null,
  "e_cas_eh": null,
  "e2_eh": null,
  "classes": {
    "Sr": {"energy_eh": null, "norm": null},
    "Si": {"energy_eh": null, "norm": null},
    "Sijrs": {"energy_eh": null, "norm": null},
    "Sijr": {"energy_eh": null, "norm": null},
    "Srsi": {"energy_eh": null, "norm": null},
    "Srs": {"energy_eh": null, "norm": null},
    "Sij": {"energy_eh": null, "norm": null},
    "Sir": {"energy_eh": null, "norm": null}
  }
}
```

This is a **schema illustration**, not measured data. Do not write literal
placeholder values as results.

## 5. Acceptance checks for every recorded result

1. The source checkpoint and run parameters are fingerprinted.
2. The state was solved on the orbitals used for pricing; residual,
   overlap/closure, and active electron count meet declared tolerances.
3. The target `L²,S²` and orbital-block configuration match the chosen
   term and intended family; an alternative term is logged separately.
4. All eight Koopmans classes are present; sum(class energies) matches
   reported E2 and PySCF's scalar kernel under the **same** policy.
5. The class norms are nonnegative, finite, and flagged if anomalously
   large; investigate denominators instead of silently rejecting data.
6. Report `E_CAS`, E2, total, class energies **and norms**, `resorted`,
   occupations, root identities, and degeneracy spread.
7. Comparing two spaces requires a `comparison_compatible` validator
   for reference, term, route, pricing policy, solver tolerance and basis.
8. Treat entropy and mutual information as useful **orbital-correlation
   indicators** only when obtained from a sufficiently broad pilot space;
   they do not supply a unique static/dynamic energy decomposition.

## 6. Proposed output figures (after calculations)

- A CAS-ladder energy three-panel analysis: `ΔE_CAS`, `ΔE2`, and `Δtotal`
  relative to one compatible reference, all in mEh.
- A **stacked class-energy** chart for the same term and same policy,
  accompanied by a class-norm chart (same order `Sr` through `Sir`).
- A **core-hole versus no-core-hole contribution** chart clearly labeled
  as a perturber-space partition.
- `⁵L` vs `⁷M`: 7s/6d/5f populations, `L²`, `S²`, and relative energies,
  without asserting the identity of the physical ground state from
  spin-free CAS/NEVPT2 alone.
- For each desired excitation, paired root-specific E2 corrections and
  the resulting **change in the excitation energy**.

**Recommended order:** reproduce trusted states → repair diagnostics →
resolve term selection → validate partition conventions → analyze class
shifts → only then discuss any approximate static/dynamic distinction.

## 7. Offline reproducible class audit

Use `summarize_historical_classes.py` for the *retained* radial-probe log:

```bash
python scripts/u14e/summarize_historical_classes.py \
  --log logs/probe_u14e_e2_radials.log \
  --csv /tmp/u14e_classes.csv --summary-csv /tmp/u14e_groups.csv
```

This script validates all eight classes for `base`, `7p`, `7d`, and `5f`
and exports default and as-solved NEVPT2 energies separately. For example,
the archived default-pricing totals (mEh) are `-342.7183`, `-343.1608`,
`-317.4988`, and `-330.3586`, respectively. The `7p` as-solved total
is `-343.8545` mEh. These numbers **come from the archived log**;
they are not outputs of fresh quantum-chemical calculations.
