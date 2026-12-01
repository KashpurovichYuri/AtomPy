"""Offline, dependency-free audit of U14e's term_correlation.json.

This script DOES NOT run PySCF or estimate missing wavefunction
probabilities.  It reads a store of either schema -- the archived one
(schema 1: ``e_cas_meh`` is root 0, ``total_term_meh`` is root-0 E_CAS
plus the term-mean E2) or a certified one (schema 2: every energy by
its readout convention) -- and its report says which convention it
shows.  It produces a compact, reproducible report and a
machine-readable class table.  Run from any directory:
    python scripts/u14e/correlation_audit.py --write [--store PATH]
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path

STORE = Path(__file__).with_name("term_correlation.json")
REPORT = Path(__file__).with_name("CORRELATION_AUDIT.md")
CSV = Path(__file__).with_name("NEVPT_CLASS_DELTAS.csv")
CLASSES = ("Sr", "Si", "Sijrs", "Sijr", "Srsi", "Srs", "Sij", "Sir")
NO_HOLE = {"Sr", "Srs"}
# what the three compared records of one store must share
ALIKE = ("reference_hash", "basis_hash", "ecp_hash", "hamiltonian",
         "partition_policy", "route", "pyscf")
SUM_TOL = 1e-4      # mEh: a class sum or a total against its parts


def as_schema_one(r: dict) -> dict:
    """A record of either store schema under the schema-1 names.

    Parameters
    ----------
    r : a record.

    Returns
    -------
    A copy whose ``e_cas_meh`` is the root-0 E_CAS and whose
    ``total_term_meh`` is the term-mean total, read from the schema-2
    names where the record carries them.
    """
    if "e_cas_root0_meh" not in r:
        return dict(r)
    return {**r, "e_cas_meh": r["e_cas_root0_meh"],
            "total_term_meh": r.get("total_term_mean_meh")}


def load_checked(path=STORE):
    """Load a store; reject damaged class sums, energy totals, missing
    data and mixed policies.

    Parameters
    ----------
    path : the store (default: the one beside this script).

    Returns
    -------
    ``(store, by_state, sha256)`` -- the store with its records under
    the schema-1 names (:func:`as_schema_one`), the records by state
    key, the file's digest.

    Raises
    ------
    ValueError : a check fails (the message names it).
    """
    path = Path(path)
    store = json.loads(path.read_text(encoding="utf-8"))
    store["records"] = [as_schema_one(r) for r in store["records"]]
    by_state = {r["state"]: r for r in store["records"]}
    if len(by_state) != len(store["records"]):
        raise ValueError("duplicate state key")
    needed = {"5Lo@4-12m", "5Lo@6-13", "7Mo@6-13"}
    if not needed <= by_state.keys():
        raise ValueError(f"missing state keys: {sorted(needed - by_state.keys())}")
    for r in store["records"]:
        if set(r["classes_meh"]) != set(CLASSES):
            raise ValueError(f"incomplete NEVPT2 classes: {r['state']}")
        if set(r["class_norms"]) != set(CLASSES):
            raise ValueError(f"incomplete class norms: {r['state']}")
        if abs(sum(r["classes_meh"].values()) - r["e2_root0_meh"]) > SUM_TOL:
            raise ValueError(f"NEVPT2 class-sum mismatch: {r['state']}")
        if abs(r["e_cas_meh"] + r["e2_root0_meh"]
               - r["total_root0_meh"]) > SUM_TOL:
            raise ValueError(f"root-0 total-energy mismatch: {r['state']}")
        if r["e2_term_mean_meh"] is not None:
            # schema 2: the mean of the per-root totals; schema 1: root-0
            # E_CAS + term-mean E2 (they differ by the term's E_CAS spread)
            total = ((r["e_cas_term_mean_meh"] if "e_cas_term_mean_meh" in r
                      else r["e_cas_meh"]) + r["e2_term_mean_meh"])
            if abs(total - r["total_term_meh"]) > SUM_TOL:
                raise ValueError(f"term total-energy mismatch: {r['state']}")
        if any(n < 0 for n in r["class_norms"].values()):
            raise ValueError(f"negative class norm: {r['state']}")
        if abs(sum(r["electrons_per_l"].values())
               - (4 if r["state"].startswith("5Lo@4-12m") else 6)) > SUM_TOL:
            # the store holds either four or six explicitly active electrons
            raise ValueError(f"active-electron population mismatch: {r['state']}")
    a, b, small = [by_state[x] for x in ("5Lo@6-13", "7Mo@6-13", "5Lo@4-12m")]
    for key in ALIKE:
        if len({a.get(key), b.get(key), small.get(key)}) != 1:
            raise ValueError(f"incompatible runs for comparison: {key}")
    codes = {r.get("code_digest") for r in (a, b, small)}
    if len(codes) > 1:      # two codes, or one record that names its code
        raise ValueError("incompatible runs for comparison: code_digest")
    if any(str(r["conv"]).endswith("*") for r in (a, b, small)):
        raise ValueError("nonconverged source in comparison")
    return store, by_state, hashlib.sha256(path.read_bytes()).hexdigest()


def bounds_from_mean(n):
    """Physical bounds on P(n_s = 2) from the spin-summed 1-RDM only:
    with ``n_s = p1 + 2 p2`` and ``p0 + p1 + p2 = 1``,
    ``max(0, n_s - 1) <= p2 <= n_s / 2``.

    Parameters
    ----------
    n : the spatial orbital's mean occupation.

    Returns
    -------
    ``(least, greatest)`` admissible P(n_s = 2).

    Raises
    ------
    ValueError : ``n`` lies outside [0, 2].
    """
    if not 0 <= n <= 2:
        raise ValueError(f"invalid spatial orbital occupation: {n}")
    return max(0.0, n - 1.0), n / 2.0


def class_deltas(a, b):
    """The eight classes' differences ``a - b`` (both records: root-0
    class prices), each split by the symmetric algebraic identity
    ``dE = dN * mean(R) + dR * mean(N)`` with ``N`` the reported class
    norm and ``R = E / N``.  The split is NOT a numerator/denominator
    or static/dynamic decomposition.

    Parameters
    ----------
    a, b : records.

    Returns
    -------
    One dict per class.

    Raises
    ------
    ValueError : the identity fails on a class.
    """
    result = []
    for k in CLASSES:
        e_a, e_b = a["classes_meh"][k], b["classes_meh"][k]
        n_a, n_b = a["class_norms"][k], b["class_norms"][k]
        r_a = e_a / n_a if n_a else None
        r_b = e_b / n_b if n_b else None
        norm = (n_a - n_b) * (r_a + r_b) / 2 if r_a is not None and r_b is not None else None
        ratio = (r_a - r_b) * (n_a + n_b) / 2 if r_a is not None and r_b is not None else None
        if norm is not None and abs(norm + ratio - (e_a - e_b)) > 1e-8:
            raise ValueError(f"split identity failed: {k}")
        result.append(dict(class_label=k, group="no inactive hole" if k in NO_HOLE
                           else "with inactive hole", e5_meh=e_a, e7_meh=e_b,
                           delta_e_meh=e_a - e_b, norm5=n_a, norm7=n_b,
                           e_per_norm5_meh=r_a, e_per_norm7_meh=r_b,
                           norm_term_meh=norm, ratio_term_meh=ratio))
    return result


def render(store, by_state, digest):
    """The audit's report and its class table.

    Parameters
    ----------
    store : the store (its records under the schema-1 names).
    by_state : the records by state key.
    digest : the store file's sha256.

    Returns
    -------
    ``(the Markdown report, the class rows)``.
    """
    a, b, small = [by_state[x] for x in ("5Lo@6-13", "7Mo@6-13", "5Lo@4-12m")]
    rows = class_deltas(a, b)
    s = a["electrons_per_l"]["0"]
    lo, hi = bounds_from_mean(s)
    e4 = small["e_cas_meh"]
    # the archived store formed its total as root-0 E_CAS + term-mean E2;
    # schema 2 stores the mean of the per-root totals
    total_note = ("Δtotal = root-0 E_CAS + term-mean E2 (the archived convention)"
                  if "e_cas_root0_meh" not in a else
                  "Δtotal = the term mean of the per-root totals")
    # which term of the identity carries the larger part, class by class
    by_norm = [f"`{r['class_label']}`" for r in rows
               if r["norm_term_meh"] is not None
               and abs(r["norm_term_meh"]) > abs(r["ratio_term_meh"])]
    by_ratio = [f"`{r['class_label']}`" for r in rows
                if r["ratio_term_meh"] is not None
                and abs(r["ratio_term_meh"]) >= abs(r["norm_term_meh"])]
    def d(x):
        return f"{x:+.3f}"
    lines = [
        "# U14e: offline correlation audit", "",
        f"Source: `term_correlation.json`, SHA-256 `{digest}`.",
        f"Run: `{store['meta'].get('run_digest') or store['meta'].get('run_hash')}` (PySCF {store['meta']['pyscf']}).",
        "**Historical data only; no new CASSCF/NEVPT2 calculation.**", "",
        "## Two comparisons with different meanings", "",
        f"All values in mEh relative to the same ROHF reference; `E2` below is the **term mean**; {total_note}.", "",
        "| Δ (to − from) | ΔE_CAS | ΔE2 (term mean) | Δtotal |",
        "|---|---:|---:|---:|",
        f"| ⁵L° CAS(6,13) − ⁵L° CAS(4,12) | {d(a['e_cas_meh']-e4)} | {d(a['e2_term_mean_meh']-small['e2_term_mean_meh'])} | {d(a['total_term_meh']-small['total_term_meh'])} |",
        f"| ⁷M° − ⁵L°, both CAS(6,13) | {d(b['e_cas_meh']-a['e_cas_meh'])} | {d(b['e2_term_mean_meh']-a['e2_term_mean_meh'])} | {d(b['total_term_meh']-a['total_term_meh'])} |",
        "",
        "The first row changes the partition within **one term**; the second is a **term gap**. Neither ΔE_CAS is an intrinsic static-correlation energy.",
        "",
        "## 7s probability bounds: an unusual but rigorous 1-RDM inference", "",
        f"For ⁵L° CAS(6,13), `n_7s = {s:.6f}` from the active density, projected onto the s channel; this is **not** a Löwdin or natural-orbital population analysis.",
        "Let `p0`, `p1`, `p2` be probabilities of zero, one, two 7s electrons. Then `n_7s = p1 + 2 p2` and `p0+p1+p2=1`.",
        f"Thus **{lo*100:.3f}% ≤ p2 ≤ {hi*100:.3f}%**, "
        f"and **{(1-hi)*100:.3f}% ≤ P(7s not doubly occupied) ≤ {(1-lo)*100:.3f}%**.",
        "A 2-RDM or CI-determinant occupancy mask is required to determine `p2` exactly; do not infer a 7s→6d promotion probability from the mean occupation alone.",
        f"For the spin-pure ⁷M° (S=3, six active electrons), double occupation is forbidden in a maximal-spin state: `p2 = 0`, `p1 ≈ {b['electrons_per_l']['0']:.6f}`.",
        "",
        "## Eight external NEVPT2 classes, **root 0 only**", "",
        "Convention: **ΔE_class = E_class(⁵L°) − E_class(⁷M°)**. Unlike the term-gap row above, this is in the opposite direction and uses root 0. The sign is stated explicitly to avoid ambiguity.",
        "",
        "| Class | Group | E2(⁵L°) | E2(⁷M°) | ΔE2 | norm ⁵L° | norm ⁷M° |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    for r in rows:
        lines.append(f"| `{r['class_label']}` | {r['group']} | {r['e5_meh']:.3f} | {r['e7_meh']:.3f} | {r['delta_e_meh']:+.3f} | {r['norm5']:.5f} | {r['norm7']:.5f} |")
    lines += ["", "**Ranked signed class contributions** (bar length ∝ |ΔE2|; `−` stabilizes ⁵L°):", "",
              "| Class | Signed ΔE2 | Relative magnitude |", "|---|---:|---|"]
    scale = max(abs(r["delta_e_meh"]) for r in rows)
    for r in sorted(rows, key=lambda x: -abs(x["delta_e_meh"])):
        bar = "█" * max(1, round(15 * abs(r["delta_e_meh"]) / scale))
        sign = "−" if r["delta_e_meh"] < 0 else "+"
        lines.append(f"| `{r['class_label']}` | {r['delta_e_meh']:+.3f} | {sign}{bar} |")
    lines += ["", f"Root-0 class difference: **{sum(r['delta_e_meh'] for r in rows):+.3f} mEh**; "
               f"term-mean difference: **{a['e2_term_mean_meh']-b['e2_term_mean_meh']:+.3f} mEh**. They should not be silently conflated.", ""]
    by_group = {g: sum(x['delta_e_meh'] for x in rows if x['group'] == g)
                for g in ("with inactive hole", "no inactive hole")}
    lines += ["| Perturber-space group | ΔE2(⁵L°−⁷M°), root 0 | Fraction of signed total |",
              "|---|---:|---:|"]
    dt = sum(by_group.values())
    for g, v in by_group.items():
        lines.append(f"| {g} | {v:+.3f} mEh | {v/dt*100:.1f}% |")
    lines += ["", "These are *perturber-space* classes, **not** shell-specific or uniquely static/dynamic energies.", "",
              "## What explains large class differences? A diagnostic identity", "",
              "Set `N = reported class norm`, `R = E2_class/N`. The **exact algebraic identity** is",
              "`ΔE = (N_5−N_7)(R_5+R_7)/2 + (R_5−R_7)(N_5+N_7)/2`.",
              "It describes where a class difference is concentrated in the *reported norm* versus *energy-per-norm*. It is **not** a physical decomposition into matrix-element and denominator effects. For strongly contracted NEVPT2, do not interpret `R` as a specific orbital excitation denominator without checking PySCF definitions.", "",
              "| Class | ΔE from norm term | ΔE from ratio term |",
              "|---|---:|---:|"]
    for r in rows:
        if r['norm_term_meh'] is not None:
            lines.append(f"| `{r['class_label']}` | {r['norm_term_meh']:+.3f} | {r['ratio_term_meh']:+.3f} |")
    lines += ["", "The norm term supplies the larger part of the class difference in "
               + (", ".join(by_norm) if by_norm else "no class")
               + "; the ratio term in " + (", ".join(by_ratio) if by_ratio else "no class")
               + ". This is a **priority for deeper analysis**, not proof of a 7s-specific causal channel.", "",
              "## Next measurements (do not estimate from this JSON)", "",
              "1. Read the stored, root-specific CI arrays + active MO column mapping and compute `p0,p1,p2`, configuration-sector weights and consistency with `n_7s`; this source JSON lacks the needed CI amplitudes.",
              "2. At one fixed CAS(6,13) orbital basis and the same LS term, compare the CI space with the 7s **forced doubly occupied** against the unrestricted six-electron CAS. Keep the two CI Hamiltonians and physical spin/term constraints consistent.",
              "3. Inspect the contributions to `Sr`, `Sir`, `Si`, `Srs` by available angular/radial excitation blocks and PySCF's contraction; clearly label any decomposition of internally contracted vectors as representation-dependent.",
              "4. Do **not** start a large CAS(6,N) ladder yet: validate the above cheaper checks first.", ""]
    return "\n".join(lines), rows


def main(argv=None):
    """The command line: audit the store; print the report, or write it
    and the class table beside the store (``--write``).

    Parameters
    ----------
    argv : the arguments (default: ``sys.argv[1:]``).

    Returns
    -------
    The exit status.
    """
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--store", type=Path, default=STORE)
    p.add_argument("--write", action="store_true", help="write sibling Markdown + CSV")
    args = p.parse_args(argv)
    store, states, digest = load_checked(args.store)
    report, rows = render(store, states, digest)
    if not args.write:
        print(report)
        return 0
    out = args.store.parent
    (out / REPORT.name).write_text(report, encoding="utf-8")
    with (out / CSV.name).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Audited {len(store['records'])} records; wrote {REPORT.name} and {CSV.name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
