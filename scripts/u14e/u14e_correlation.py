"""The term-resolved correlation read: ONE machine-readable record per
state (and per level frozen in a window), the records validated, the
tables rendered.

THE QUESTION (the review wave, map F15/F16): what does releasing the
7s^2 pair do to the ground term, 5L of 5f^3 6d 7s^2 -- and how do the
terms of the six-electron window order once the external correlation
is counted?  The term is read at CAS(4,12)m (the pair in the frozen
core) and at CAS(6,13) (the pair active; the term held by its spin,
``vv.routes.radial_sa(spin=2)``), each at its own orbital optimum;
7M of 5f^3 6d^2 7s and the even 5L of 5f^2 6d^2 7s^2 are solved
beside them for the term gaps.  Inside each optimized window every
complete declared level is also priced where it lies (frozen): E(2)
compared inside ONE window, the orbitals held.

THE RULE (the user's, 2026-11-30): no delta is printed between two
records whose (reference hash, basis/ECP hashes, route, tie, term key
where the comparison is a same-term one, convergence class) do not
match -- :func:`comparison_compatible` refuses the rest.

THE NAMES (CORRELATION_ANALYSIS.md): ``E_CAS`` is the energy of a
certified state; ``Delta_E_CAS`` against another record is a
variational / model-space shift, never "the static correlation
energy"; ``E2_external`` is the second-order correction for a state
and a partition, never "the dynamic correlation energy".  The eight
Koopmans classes are grouped by perturber topology -- with / without a
hole in the inactive space -- and that group is a partition of the
PERTURBER SPACE, not of any physical correlation energy.

THE PARTITION.  One policy: the window as solved.  PySCF's prelude
re-partitions an active natural orbital occupied below
``FRAC_OCC_THRESHOLD`` with the virtuals; every record carries
``resorted`` (how many it would move): where it is 0 the two
partitions coincide and the policy question is void.

Per state: E_CAS (root 0), E(2) of every component by the kernel (the
term mean and its spread: one component of a degenerate manifold is
gauge-dependent), root 0 by the class recipe too
(``vv.pricing.price_classes``; the class sum against the kernel
recorded), the electrons per l, and the route's certificates (closure,
parity, purity, the eigenvector residual, the other-spin roots below).

Store: ``scripts/u14e/term_correlation.json``; renders:
``TERM_CORRELATION.md`` and ``.csv`` beside it; the log is the
record's companion.  Each solved state is dumped under
``elements/U14e/rungs/review_<tag>.chk`` (gitignored; a distinct
provenance name, never the trusted rung's).

Run from the repo root -- one detached process:
    OMP_NUM_THREADS=32 python scripts/u14e/u14e_correlation.py --tie \\
        [--states 5Lo@4-12m 5Lo@6-13] | tee logs/u14e_correlation.log
    python scripts/u14e/u14e_correlation.py --render   # the tables from the store, no calculation
"""

import argparse
import csv
import hashlib
import json
import platform
import subprocess
import sys
import time
import warnings
from importlib.metadata import version
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

warnings.simplefilter("ignore")

import numpy as np  # noqa: E402
from pyscf import fci, lib  # noqa: E402

from atomterm.windows import l_per_row  # noqa: E402

from vv import cases as ladder  # noqa: E402
from vv.pricing import (ensemble_occupations, partition_as_solved,  # noqa: E402
                        price_classes, price_pyscf, resorted)
from vv.reference import Substrate, rohf_energy  # noqa: E402
from vv.routes import _cold, radial_sa, term_levels  # noqa: E402
from vv.windows import ActiveSpace  # noqa: E402

HOME = Path(__file__).resolve().parents[2]
OUT = HOME / "scripts" / "u14e"
RUNGS = HOME / "elements" / "U14e" / "rungs"
STORE = OUT / "term_correlation.json"
TABLE = OUT / "TERM_CORRELATION.md"
CSVT = OUT / "TERM_CORRELATION.csv"
HASHED = ("elements/U14e/rungs/rohf.chk", "data/u_dyall_cut_basis.txt",
          "data/u_stuttgart_rlc_ecp78.txt")
POLICY = "as_solved"
CLASSES = ("Sr", "Si", "Sijrs", "Sijr", "Srsi", "Srs", "Sij", "Sir")
NO_INACTIVE_HOLE = ("Sr", "Srs")     # the perturbers without an inactive hole
FROZEN_ROOTS = 130                   # the cold solve's depth in an optimized window
EH_EV = 27.211386245988

# the terms: key -> (name, (<L^2>, <S^2>, parity), components in the sector)
TERMS = {
    "5Lo": ("5L° of 5f³6d7s² (odd; the ground term)", (72.0, 6.0, -1.0), 17),
    "5Le": ("5L of 5f²6d²7s² (even)", (72.0, 6.0, 1.0), 17),
    "7Mo": ("7M° of 5f³6d²7s (odd)", (90.0, 12.0, -1.0), 19),
    "5Ko": ("5K° of 5f³6d7s² (odd)", (56.0, 6.0, -1.0), 15),
}
# the states at their own optima: tag -> (the window's builder, its
# name, the term, the held spin or None)
STATES = {
    "5Lo@4-12m": ("(4,12)m",
                  lambda sub: ladder.CASES["(4,12)m"].window(sub).space,
                  "5Lo", 2),
    "5Lo@6-13": ("(6,13)m",
                 lambda sub: ladder.window_6_13_m(sub).space, "5Lo", 2),
    "7Mo@6-13": ("(6,13)m",
                 lambda sub: ladder.window_6_13_m(sub).space, "7Mo", None),
    "5Le@6-13": ("(6,13)@r1",
                 lambda sub: ladder.CASES["(6,13)@r1"].window(sub).space,
                 "5Le", None),
}
# (from, to, a same-term comparison?)
COMPARISONS = (("5Lo@4-12m", "5Lo@6-13", True),
               ("7Mo@6-13", "5Lo@6-13", False),
               ("5Lo@6-13", "5Le@6-13", False))
# the window whose frozen levels the table shows (the parent's own)
SHOWN_WINDOW = "5Lo@6-13"

E_ROHF = HASHES = RUN_HASH = None
TIE = False


def _sha(rel) -> str:
    return hashlib.sha256((HOME / rel).read_bytes()).hexdigest()


def electrons_per_l(mol, active, dms, s) -> dict:
    """The electrons of the mean active 1-RDM on each angular momentum:
    ``Tr[rho_l S_l]`` with ``rho = C D C^T`` -- gauge-invariant inside
    an lm-resolved active span (for lm-pure columns, the diagonal sum
    over the l columns)."""
    rows = l_per_row(mol)
    rho = active @ (sum(dms) / len(dms)) @ active.T
    return {l: float(np.real(np.trace(rho[np.ix_(idx, idx)]
                                      @ s[np.ix_(idx, idx)])))
            for l in sorted(set(rows.tolist()))
            for idx in [np.flatnonzero(rows == l)]}


def _rdm(st):
    return fci.direct_spin1.make_rdm1(st.ci, st.ncas, st.nelecas)


def _both(meh, fmt="{:+.3f} / {:+.4f}") -> str:
    """One quantity in the table's slash form: mEh / eV."""
    return "—" if meh is None else fmt.format(meh, meh * EH_EV / 1e3)


# ------------------------------------------------------------------- the runs

def dump(tag, sol) -> None:
    """The solved state under its own provenance name (never the trusted
    rung's)."""
    path = RUNGS / f"review_{tag.replace('@', '_')}.chk"
    st = sol.states[0]
    lib.chkfile.save(str(path), "review/mo", np.asarray(st.mo_coeff))
    lib.chkfile.save(str(path), "review/ci",
                     np.asarray([s.ci for s in sol.states]))
    lib.chkfile.save(str(path), "review/e_cas",
                     np.asarray([s.e_cas for s in sol.states]))
    lib.chkfile.save(str(path), "review/ncas",
                     np.asarray([st.ncore, st.ncas, *st.nelecas]))


def solve(sub, tag, tie) -> dict:
    """One state at its own constrained optimum."""
    window, build, term_key, spin = STATES[tag]
    name, term, n = TERMS[term_key]
    kwargs = {"spin": spin, "strict": False, **({"tie": True} if tie else {})}
    t0 = time.time()
    sol = radial_sa(sub, build(sub), term, n, level=0, **kwargs)
    c = sol.certificate
    e = np.array([st.e_ref for st in sol.states])
    print(f"===== {tag}: {name} | {n} components | {sol.conv} in "
          f"{time.time() - t0:.0f} s | E_CAS (term mean) "
          f"{(e.mean() - E_ROHF) * 1e3:+.3f} mEh, spread "
          f"{(e.max() - e.min()) * 1e3:.2e} | closure {c['closure']:.1e}, "
          f"anisotropy {c.get('anisotropy')}, purity {c.get('purity')}, "
          f"parity {c.get('parity')}, eigvec residual "
          f"{c.get('eigvec', float('nan')):.1e}, foreign below "
          f"{c.get('foreign_below')}", flush=True)
    dump(tag, sol)
    return {"tag": tag, "term": term_key, "window": window, "sol": sol,
            "states": list(sol.states), "certificates": c, "conv": sol.conv,
            "route": "radial@pur"}       # the hold is a solver, not a route


def frozen_levels(sub, run) -> list[dict]:
    """Every complete declared level of the state's converged window:
    root 0 of each as a state solved in that window (the orbitals
    held)."""
    st0 = run["sol"].states[0]
    space = ActiveSpace(st0.mo_coeff, st0.ncore, st0.ncas, st0.nelecas)
    states, meters = _cold(sub, space, space.mo, FROZEN_ROOTS, parity=True)
    out = []
    for key, (name, term, n) in TERMS.items():
        for j, c in enumerate(lev for lev in term_levels(states, meters, term, n)
                              if len(lev) == n):
            # the term's first level keeps the plain tag; a second one
            # carries its level (the record's key must be unique)
            out.append({"tag": f"{run['tag']}/{key}" + (f" L{j}" if j else ""),
                        "term": key,
                        "window": run["window"], "states": [states[c[0]]],
                        "certificates": None, "conv": "frozen",
                        "route": run["route"]})
            print(f"  frozen in {run['tag']}: {key} level {j}, roots "
                  f"{c[0]}..{c[-1]} at "
                  f"{(states[c[0]].e_ref - E_ROHF) * 1e3:+.3f} mEh", flush=True)
    return out


def price(states, classes=False) -> dict:
    """E(2) of the given states with the window as solved: every state
    by the kernel; root 0 also by the class recipe."""
    t0 = time.time()
    with partition_as_solved():
        e2 = [price_pyscf(st) for st in states]
        row = price_classes(states[0]) if classes else None
    out = {"e2": e2, "seconds": time.time() - t0}
    if row is not None:
        out["classes"] = {c.label: {"energy": c.energy, "norm": c.norm}
                          for c in row.classes}
        out["class_sum"] = float(sum(c.energy for c in row.classes))
    return out


# ------------------------------------------------------------------ records

def record(sub, run) -> dict:
    """One record: a state (at its own optimum, or frozen in a window)."""
    states = run["states"]
    full = run["certificates"] is not None    # a term at its own optimum
    st0 = states[0]
    priced = price(states if full else [st0], classes=True)
    e2 = np.array(priced["e2"]) * 1e3
    c = run["certificates"] or {}
    rec = {
        "run_hash": RUN_HASH,
        "reference_hash": HASHES[HASHED[0]],
        "basis_hash": HASHES[HASHED[1]],
        "ecp_hash": HASHES[HASHED[2]],
        "hamiltonian": "spin-free, scalar-relativistic ECP (78 core electrons)",
        "state": run["tag"],
        "term": run["term"],
        "term_key": list(TERMS[run["term"]][1]),
        "window": run["window"],
        "solved_in": run["tag"].split("/")[0],
        "route": run["route"],
        "spin_held": c.get("spin"),
        "tie": TIE,
        "conv": run["conv"],
        "partition_policy": POLICY,
        "resorted": resorted(st0),
        "e_cas_eh": st0.e_ref,
        "e_cas_meh": (st0.e_ref - E_ROHF) * 1e3,
        "e2_root0_meh": float(e2[0]),
        "e2_term_mean_meh": float(e2.mean()) if full else None,
        "e2_term_spread_meh": float(np.ptp(e2)) if full else None,
        "total_root0_meh": (st0.e_ref - E_ROHF) * 1e3 + float(e2[0]),
        "total_term_meh": ((st0.e_ref - E_ROHF) * 1e3 + float(e2.mean())
                           if full else None),
        "classes_meh": {k: v["energy"] * 1e3
                        for k, v in priced["classes"].items()},
        "class_norms": {k: v["norm"] for k, v in priced["classes"].items()},
        "electrons_per_l": electrons_per_l(st0.mol, st0.active, [_rdm(st0)],
                                           st0.mf.get_ovlp()),
        "natural_occupations": (ensemble_occupations(states).tolist()
                                if full else None),
        # a frozen level carries no certificates of its own (the window's
        # state does)
        "certificates": ({k: c.get(k) for k in (
            "ortho", "residual", "eigvec", "core_leak", "closure",
            "anisotropy", "parity", "purity", "foreign_below",
            "level_gap", "level_below")} if full else None),
    }
    rec["class_sum_meh"] = priced["class_sum"] * 1e3
    rec["class_sum_dev_meh"] = rec["class_sum_meh"] - rec["e2_root0_meh"]
    groups = {}
    for k, v in rec["classes_meh"].items():
        g = "no_inactive_hole" if k in NO_INACTIVE_HOLE else "with_inactive_hole"
        groups[g] = groups.get(g, 0.0) + v
    rec["perturber_groups_meh"] = groups
    g = rec["perturber_groups_meh"]
    print(f"  [{run['tag']}] E_CAS {rec['e_cas_meh']:+9.3f} | "
          f"E2 root 0 {rec['e2_root0_meh']:+9.3f} | "
          + (f"term mean {rec['e2_term_mean_meh']:+9.3f} (spread "
             f"{rec['e2_term_spread_meh']:.3f}) | " if full else "")
          + f"total {rec['total_term_meh'] or rec['total_root0_meh']:+9.3f} "
          f"mEh | resorted {rec['resorted']} | class sum - kernel "
          f"{rec['class_sum_dev_meh']:+.1e} mEh | inactive hole "
          f"{g['with_inactive_hole']:+.3f} / none "
          f"{g['no_inactive_hole']:+.3f} ({priced['seconds']:.0f} s)",
          flush=True)
    return rec


def comparison_compatible(a: dict, b: dict) -> None:
    """Refuse a delta between two records that do not share the
    reference, the basis and the ECP, the route, the tie, or of which
    either is not converged."""
    for key in ("reference_hash", "basis_hash", "ecp_hash", "route", "tie"):
        if a[key] != b[key]:
            raise ValueError(
                f"records {a['state']!r} and {b['state']!r} differ in "
                f"{key}: {a[key]!r} vs {b[key]!r} -- no delta between them")
    for r in (a, b):
        if str(r["conv"]).endswith("*"):
            raise ValueError(f"record {r['state']!r} is not converged "
                             f"({r['conv']})")


def deltas(records, a_tag, b_tag, same_term) -> dict:
    """``b - a`` between two optimized states that are comparable (and
    of one term where ``same_term``): the E2 term means."""
    a, b = (next(r for r in records if r["state"] == tag) for tag in (a_tag, b_tag))
    comparison_compatible(a, b)
    if same_term and a["term_key"] != b["term_key"]:
        raise ValueError(f"{a_tag} and {b_tag} are not the same term")
    return {"from": a_tag, "to": b_tag, "same_term": same_term,
            "d_e_cas_meh": b["e_cas_meh"] - a["e_cas_meh"],
            "d_e2_meh": b["e2_term_mean_meh"] - a["e2_term_mean_meh"],
            "d_total_meh": b["total_term_meh"] - a["total_term_meh"]}


# ------------------------------------------------------------------ renders

def _sci(v, fmt=".1e"):
    return "—" if v is None else format(v, fmt)


def render(meta, records, comps) -> None:
    # a state at its own optimum carries the term means; a frozen level
    # does not (JSON turns the electrons-per-l keys to strings)
    parent = next((r for r in records if r["state"] == SHOWN_WINDOW), None)
    own = [r for r in records if r["e2_term_mean_meh"] is not None]
    # the levels around the parent in its own window; the parent itself
    # (its own window's first level) is not repeated
    frozen = [r for r in records if r["e2_term_mean_meh"] is None
              and r["solved_in"] == SHOWN_WINDOW
              and r["state"] != f"{SHOWN_WINDOW}/{parent['term']}"]
    other_windows = sorted({r["solved_in"] for r in records
                            if r["e2_term_mean_meh"] is None
                            and r["solved_in"] != SHOWN_WINDOW})
    lines = ["# U14e -- the term-resolved correlation read", "",
             f"Generated {meta['when']} by `scripts/u14e/u14e_correlation.py` "
             f"(pyscf {meta['pyscf']}; m-tied windows, tie = {meta['tie']}; "
             f"run hash `{meta['run_hash'][:16]}`).  mEh against the ROHF rung "
             "/ eV.  `E_CAS` is a certified state's energy (root 0); `E2` the "
             "strongly contracted NEVPT2 correction with the window as solved "
             f"(the term mean over the components and its spread); neither is "
             "a static or a dynamic correlation energy.  Every class sum "
             f"reproduces the kernel within {max(abs(r['class_sum_dev_meh']) for r in records):.0e} mEh; "
             "PySCF's prelude would re-partition nothing on these states "
             f"(resorted {max(r['resorted'] for r in records)} everywhere).  "
             "The records: `term_correlation.json`.", ""]
    lines += ["**The states at their own optima**", "",
              "| state | term | E_CAS | E2 (spread) | total | s / d / f "
              "electrons | closure | purity (var L², S²) | parity | residual "
              "| other-spin roots below |",
              "|---|---|---:|---|---:|---|---:|---|---|---:|---|"]
    for r in own:
        c = r["certificates"]
        e = r["electrons_per_l"]           # JSON keys: strings
        fb = c.get("foreign_below")
        lines.append(
            f"| `{r['state']}` | {TERMS[r['term']][0]} | {_both(r['e_cas_meh'])} "
            f"| {_both(r['e2_term_mean_meh'])} ({r['e2_term_spread_meh']:.3f}) "
            f"| {_both(r['total_term_meh'])} | {e['0']:.2f} / "
            f"{e['2']:.2f} / {e['3']:.2f} | "
            f"{_sci(c.get('closure'))} | "
            f"{_sci((c.get('purity') or (None,))[0])}, "
            f"{_sci((c.get('purity') or (None, None))[1])} | "
            f"{_sci((c.get('parity') or (None,))[0], '+.4f')} | "
            f"{_sci(c.get('eigvec'))} | "
            f"{'—' if fb is None else f'{fb[0]}, ' + ('—' if fb[1] != fb[1] else _both(fb[1], '{:.3f} / {:+.4f}'))} |")
    lines += ["", "**The matched comparisons (`to` minus `from`; the E2 term "
              "means)**", "",
              "| from | to | same term | ΔE_CAS | ΔE2 | Δtotal |",
              "|---|---|---|---:|---:|---:|"]
    for d in comps:
        lines.append(
            f"| `{d['from']}` | `{d['to']}` | "
            f"{'yes' if d['same_term'] else 'no (a term gap)'} | "
            f"{_both(d['d_e_cas_meh'])} | {_both(d['d_e2_meh'])} | "
            f"{_both(d['d_total_meh'])} |")
    lines += ["", "Every comparison passed `comparison_compatible` (one "
              "reference, basis, ECP, route and tie; both converged).", ""]
    lines += ["**The eight Koopmans classes of root 0 (mEh; the norm in "
              "brackets) -- a partition of the PERTURBER SPACE, not of a "
              "physical correlation energy**", "",
              "| state | " + " | ".join(CLASSES)
              + " | sum | with inactive hole | without |",
              "|---|" + "---:|" * (len(CLASSES) + 3)]
    for r in own + frozen:
        g = r["perturber_groups_meh"]
        cells = " | ".join(f"{r['classes_meh'][k]:+8.3f} "
                           f"({r['class_norms'][k]:.4f})" for k in CLASSES)
        lines.append(f"| `{r['state']}` | {cells} | {r['class_sum_meh']:+8.3f} | "
                     f"{g['with_inactive_hole']:+8.3f} | "
                     f"{g['no_inactive_hole']:+8.3f} |")
    if frozen:
        parent = next((r for r in own if r["state"] == SHOWN_WINDOW), None)
        lines += ["", f"**The levels of `{SHOWN_WINDOW}` (the parent's own "
                      "window), root 0 frozen where it lies, against the "
                      "parent**", "",
                  "| level | E_CAS | E2 | total |", "|---|---:|---:|---:|"]
        for r in frozen:
            if parent is None:
                break
            lines.append(
                f"| `{r['state']}` | {_both(r['e_cas_meh'] - parent['e_cas_meh'])} "
                f"| {_both(r['e2_root0_meh'] - parent['e2_root0_meh'])} | "
                f"{_both(r['total_root0_meh'] - parent['total_term_meh'])} |")
        if parent is not None:
            gaps = []
            for w in [SHOWN_WINDOW] + other_windows:
                pair = {r["term"]: r for r in records
                        if r["e2_term_mean_meh"] is None and r["solved_in"] == w
                        and r["state"] == f"{w}/{r['term']}"}
                if parent["term"] in pair and "7Mo" in pair:
                    gaps.append(f"`{w}` {_both(pair['7Mo']['total_root0_meh'] - pair[parent['term']]['total_root0_meh'], '{:+.2f} / {:+.3f}')}")
            if gaps:
                lines += ["", "7M° minus 5L° in the totals, each frozen in one "
                          "window: " + "; ".join(gaps) + "."]
    lines.append("")
    TABLE.write_text("\n".join(lines))
    with CSVT.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["state", "term", "solved_in", "e_cas_meh", "e_cas_ev",
                    "e2_root0_meh", "e2_root0_ev", "e2_term_mean_meh",
                    "e2_term_spread_meh", "total_term_meh", "total_term_ev",
                    "resorted", "class_sum_dev_meh"] + list(CLASSES))
        for r in records:
            w.writerow([r["state"], r["term"], r["solved_in"], r["e_cas_meh"],
                        r["e_cas_meh"] * EH_EV / 1e3, r["e2_root0_meh"],
                        r["e2_root0_meh"] * EH_EV / 1e3,
                        r["e2_term_mean_meh"], r["e2_term_spread_meh"],
                        r["total_term_meh"],
                        None if r["total_term_meh"] is None
                        else r["total_term_meh"] * EH_EV / 1e3,
                        r["resorted"], r["class_sum_dev_meh"]]
                       + [r["classes_meh"][k] for k in CLASSES])


# --------------------------------------------------------------------- main

def _commit() -> str:
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=HOME,
                              capture_output=True, text=True, check=True
                              ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def main(argv=None) -> int:
    global E_ROHF, HASHES, RUN_HASH, TIE
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--tie", action="store_true",
                   help="the m-tied radial parameterization (one rotation "
                        "per l) instead of the per-(l, m) mask")
    p.add_argument("--states", nargs="+", default=list(STATES),
                   choices=list(STATES),
                   help="the states to solve (default: all)")
    p.add_argument("--render", action="store_true",
                   help="re-render the tables from the store; no calculation")
    a = p.parse_args(argv)
    TIE = bool(a.tie)
    if a.render:
        store = json.loads(STORE.read_text())
        TIE = store["meta"]["tie"]
        render(store["meta"], store["records"], store["comparisons"])
        print(f"  rendered {TABLE.name}, {CSVT.name} from {STORE.name}",
              flush=True)
        return 0
    sub = Substrate.load()
    E_ROHF = rohf_energy()
    HASHES = {rel: _sha(rel) for rel in HASHED}
    RUN_HASH = hashlib.sha256(
        "".join(HASHES.values()).encode()
        + f"|{version('pyscf')}|{TIE}".encode()).hexdigest()
    t_all = time.time()
    runs = [solve(sub, tag, TIE) for tag in a.states]
    print("\n===== every complete declared level of each optimized window, "
          "priced where it lies =====", flush=True)
    frozen = [lev for run in runs for lev in frozen_levels(sub, run)]
    print("\n===== the records =====", flush=True)
    records = [record(sub, run) for run in runs + frozen]
    comps = [deltas(records, x, y, same) for x, y, same in COMPARISONS
             if {x, y} <= set(a.states)]
    print("\n===== the matched comparisons (mEh / eV; to minus from) =====",
          flush=True)
    for d in comps:
        print(f"  {d['from']:12s} -> {d['to']:12s} dE_CAS "
              f"{_both(d['d_e_cas_meh'])} | dE2 {_both(d['d_e2_meh'])} | "
              f"d_total {_both(d['d_total_meh'])}", flush=True)
    meta = {"when": time.strftime("%Y-%m-%dT%H:%M:%S"),
            "pyscf": version("pyscf"), "numpy": version("numpy"),
            "python": platform.python_version(), "commit": _commit(),
            "command": " ".join(sys.argv), "tie": TIE, "hashes": HASHES,
            "run_hash": RUN_HASH, "e_rohf": E_ROHF,
            "seconds": time.time() - t_all}
    RUNGS.mkdir(parents=True, exist_ok=True)
    STORE.write_text(json.dumps({"meta": meta, "records": records,
                                 "comparisons": comps}, indent=1) + "\n")
    render(meta, records, comps)
    print(f"\n  store {STORE.relative_to(HOME)}, table "
          f"{TABLE.relative_to(HOME)}, csv {CSVT.relative_to(HOME)}; "
          f"{time.time() - t_all:.0f} s in all", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
