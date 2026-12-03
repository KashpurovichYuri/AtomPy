"""The 7s occupation sectors of the term-resolved read's CERTIFIED
wavefunctions.

THE QUESTION (the focused review, Phase B): is the departure from 7s^2
in the 5L° parent at CAS(6,13) a SINGLE or a DOUBLE promotion -- the
probabilities p(7s^0), p(7s^1), p(7s^2), component by component -- and
where does the promoted electron go?  The mean occupation alone leaves
p2 anywhere in ``max(0, n_7s - 1) <= p2 <= n_7s / 2``; only the CI
amplitudes settle it.

THE SOURCES: the states a run dumped under its prefix
(:func:`u14e_correlation.load_review`) -- each component's CI vector on
the orbitals it was solved in -- and the store beside them, which must
validate (:func:`u14e_correlation.validate_store`): nothing is read off
an uncertified wavefunction.  Nothing is solved, nothing is priced.

THE INSTRUMENT (``vv.sectors``): the sectors by three independent
constructions, reconciled; the joint law of the electrons over the
shells.

THE 7s COLUMN: named by the S metric -- each active column's (l, m)
sector -- never by a label nor by a sorted natural-occupation list, and
cross-checked against the reference's closed s pair the window was
built from (:func:`s_pair_check`: the S-overlap of the two columns and
the pair's own s weight).  A window without an active s column (the
pair in the frozen core) is reported as such: there P(7s^2) = 1 by
construction.

THE READING: for a rotation-closed term the law of N_7s is the same for
every component (a rotational scalar): the components' spread is a
closure meter, the term's law their mean.  A maximal-spin term holds no
doubly occupied orbital: p2 = 0 there by symmetry.

Run from the repo root:
    python scripts/u14e/u14e_sectors.py --output-prefix <stem>
Writes ``<stem>.sectors.json`` (keyed by state and root) and
``<stem>.sectors.md`` beside the run's store.
"""

import argparse
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import numpy as np  # noqa: E402

import u14e_correlation as read  # noqa: E402
from atomterm.detbasis import determinant_basis  # noqa: E402
from atomterm.operators import ci_in_detbasis_order  # noqa: E402
from atomterm.windows import l_per_row  # noqa: E402

from vv import sectors  # noqa: E402
from vv.windows import pair_mo  # noqa: E402

# the window's shells, as the read names them (any other l by its number)
SHELL = {0: "7s", 2: "6d", 3: "5f"}
FLOOR = 1e-4       # below this a joint sector is not tabulated


def shell(l: int) -> str:
    """An angular momentum's name in the window."""
    return SHELL.get(l, f"l={l}")


def s_pair_check(sub, active, j: int, ncore: int) -> dict:
    """The active s column ``j`` against the reference's closed s pair
    the window was built from: the S-overlap of the two columns, and
    the pair's own weight in the l = 0 sector of the basis.

    Parameters
    ----------
    sub : the reference substrate.
    active : the state's active columns.
    j : the s column.
    ncore : the window's core pairs (the pair is sought outside them).

    Returns
    -------
    ``{"pair_column": int, "overlap": float, "pair_s_weight": float}``.
    """
    mol, mf = sub.mol, sub.mf
    s = mf.get_ovlp()
    col, v = pair_mo(mol, mf, ncore)
    rows = np.flatnonzero(l_per_row(mol) == 0)
    return {"pair_column": int(col),
            "overlap": float(abs(active[:, j] @ s @ v)),
            "pair_s_weight": float(v[rows] @ s[np.ix_(rows, rows)] @ v[rows]
                                   / (v @ s @ v))}


def _key(counts) -> str:
    """A joint sector as its electron numbers, ``"n_l1 n_l2 ..."`` over
    the window's shells (ascending ``l``) -- a JSON object key."""
    return " ".join(str(n) for n in counts)


def state_sectors(sub, tag: str, prefix=None, n_stored=None) -> dict:
    """The occupation sectors of one dumped state: every component's law
    of N_s and the term's; the joint law of the electrons over the
    shells with its moments; the s column named by the S metric and
    cross-checked against the reference's closed s pair.

    Parameters
    ----------
    sub : the reference substrate.
    tag : the state's tag (a key of ``u14e_correlation.STATES``).
    prefix : the run's output stem (default None: the canonical run).
    n_stored : the store's root-0 electron population of the s shell --
        an independent construction (PySCF's 1-RDM traced over the s AO
        rows), cross-checked against root 0's ``<N_s>`` (default None:
        no store population to compare).

    Returns
    -------
    The state's record (JSON-ready).

    Raises
    ------
    ValueError : an active column is sector-mixed -- no sharp shell law;
      root 0's ``<N_s>`` disagrees with the store's population, or the
      measured ``p2`` lies outside the bound the mean alone allows.
    """
    states, conv = read.load_review(tag, sub, prefix)
    st0 = states[0]
    term_key = read.STATES[tag][1]
    name, _term, declared = read.TERMS[term_key]
    ls = sectors.shell_of_columns(st0.mol, st0.mf.get_ovlp(), st0.active)
    dets = determinant_basis(st0.ncas, *st0.nelecas)
    out = {"state": tag, "term": term_key, "term_name": name,
           "components": len(states), "declared": declared, "conv": conv,
           "shells": [shell(l) for l in sorted(set(ls))],
           "l_of_column": ls}
    if 0 not in ls:
        out["active_s"] = None
        return out
    j = ls.index(0)
    out["s_column"] = j
    out["s_pair"] = s_pair_check(sub, st0.active, j, st0.ncore)
    roots = []
    for st in states:
        w = ci_in_detbasis_order(st.ci, st0.ncas, *st0.nelecas)
        law = sectors.orbital_sectors(dets, st.ci, j, st0.ncas, st0.nelecas)
        roots.append({"root": st.root, "e_cas": st.e_cas,
                      "p": law["p"].tolist(), "n": law["n"], "var": law["var"],
                      "deviation": law["deviation"],
                      "joint": {_key(k): v for k, v in sectors.shell_distribution(dets, w, ls, st0.ncas).items()}})
    p = np.array([r["p"] for r in roots])
    keys = sorted(set().union(*(r["joint"] for r in roots)))
    joint = {k: float(np.mean([r["joint"].get(k, 0.0) for r in roots])) for k in keys}
    mean, cov = sectors.shell_moments(
        {tuple(int(x) for x in k.split()): v for k, v in joint.items()})
    p0, _p1, p2 = p.mean(axis=0)
    n_mean = p[:, 1].mean() + 2.0 * p2          # <N_s> = p1 + 2 p2
    if not max(0.0, n_mean - 1.0) - 1e-9 <= p2 <= n_mean / 2.0 + 1e-9:
        raise ValueError(f"{tag}: p2 = {p2:.6f} lies outside the bound the mean "
                         f"allows ({max(0.0, n_mean - 1.0):.6f} .. {n_mean / 2.0:.6f})")
    if n_stored is not None and abs(roots[0]["n"] - n_stored) > 1e-9:
        raise ValueError(f"{tag}: root 0's <N_s> = {roots[0]['n']:.9f} misses the "
                         f"store's s population {n_stored:.9f}")
    out.update({
        "active_s": True,
        "n_s_stored": n_stored,
        "n_s_deviation": None if n_stored is None else roots[0]["n"] - n_stored,
        "roots": roots,
        "p_term": p.mean(axis=0).tolist(),          # (p0, p1, p2)
        "p_spread": float(np.ptp(p, axis=0).max()),  # over the components
        "n_s": float(n_mean),
        "var_s": float(np.mean([r["var"] for r in roots])),
        "deviation": max(r["deviation"] for r in roots),
        "joint": joint,
        "joint_spread": max(float(np.ptp([r["joint"].get(k, 0.0) for r in roots])) for k in keys),
        "shell_mean": mean.tolist(), "shell_cov": cov.tolist()})
    return out


def _given(joint: dict, shells: list, k: int) -> tuple[dict, float]:
    """Where the electrons sit when the s shell holds ``k`` of them: the
    joint law conditioned on ``N_s = k``, the channels below ``FLOOR``
    summed into one.

    Parameters
    ----------
    joint : the term's joint law (``state_sectors``).
    shells : the window's shells, ascending ``l``.
    k : the s shell's electron number.

    Returns
    -------
    ``(channels, rest)`` -- ``{"N_6d=2 N_5f=3": probability}`` for the
    channels at or above the floor (most probable first), and the
    conditional weight of all the others (0.0 when ``N_s = k`` is empty).
    """
    law, total = {}, 0.0
    for key, w in joint.items():
        counts = [int(x) for x in key.split()]
        if counts[0] == k:
            other = " ".join(f"N_{name}={c}" for name, c in zip(shells[1:], counts[1:]))
            law[other] = law.get(other, 0.0) + w
            total += w
    if not total:
        return {}, 0.0
    shown = {key: w / total for key, w in law.items() if w >= FLOOR * total}
    return dict(sorted(shown.items(), key=lambda kv: -kv[1])), 1.0 - sum(shown.values())


def report(results: list, meta: dict) -> str:
    """The Markdown page of the sectors.

    Parameters
    ----------
    results : :func:`state_sectors` per state.
    meta : the store's meta (the run's identity).
    """
    # the summary's columns: the shells beside the s, as the states name them
    active = [r for r in results if r["active_s"]]
    others = list(dict.fromkeys(name for r in active for name in r["shells"][1:]))
    blank = " | ".join(["—"] * (5 + len(others)))
    lines = [
        "# The 7s occupation sectors of the certified wavefunctions", "",
        f"Read from the store of run digest `{meta['run_digest'][:16]}` "
        f"(code `{meta['code_digest'][:16]}`, pyscf {meta['pyscf']}); "
        "nothing solved, nothing priced.  Every component's CI vector "
        "was read on the orbitals it was solved in; each law is three "
        "independent constructions reconciled.", "",
        "| state | term | components | p(7s⁰) | p(7s¹) | p(7s²) | ⟨N_7s⟩ "
        "| Var(N_7s) | " + " | ".join(f"Cov(N_7s, N_{name})" for name in others)
        + " | spread over the components |",
        "|" + "---|" * (9 + len(others))]
    for r in results:
        if not r["active_s"]:
            lines.append(f"| `{r['state']}` | {r['term']} | {r['components']} | {blank} "
                         "| the pair sits in the frozen core |")
            continue
        p, cov = r["p_term"], r["shell_cov"]
        lines.append(
            f"| `{r['state']}` | {r['term']} | {r['components']} | {p[0]:.6f} | {p[1]:.6f} "
            f"| {p[2]:.6f} | {r['n_s']:.6f} | {r['var_s']:.3e} | "
            + " | ".join(f"{cov[0][1 + others.index(name)]:+.3e}" for name in others)
            + f" | {r['p_spread']:.1e} |")
    lines += ["", "For each state the mean occupation alone bounds p(7s²) to "
              "`max(0, ⟨N_7s⟩ − 1) ≤ p2 ≤ ⟨N_7s⟩ / 2`; the table gives the "
              "measured value.", ""]
    for r in results:
        if not r["active_s"]:
            continue
        pair = r["s_pair"]
        lines += [f"## `{r['state']}`", "",
                  f"The 7s column: active column {r['s_column']}, the only "
                  f"l-pure s column of the window (S metric); its S-overlap with "
                  f"the reference's closed s pair (occupied column "
                  f"{pair['pair_column']}, itself {pair['pair_s_weight']:.6f} s) "
                  f"is {pair['overlap']:.6f}.  The constructions agree to "
                  f"{r['deviation']:.1e} on every component.", "",
                  "**The joint law P(" + ", ".join(f"N_{name}" for name in r["shells"])
                  + ")** (the term's; the electrons conserved):", "",
                  "| " + " | ".join(f"N_{name}" for name in r["shells"])
                  + " | probability |", "|" + "---:|" * (len(r["shells"]) + 1)]
        for key, w in sorted(r["joint"].items(), key=lambda kv: -kv[1]):
            if w >= FLOOR:
                lines.append(f"| {key.replace(' ', ' | ')} | {w:.6f} |")
        shown = sum(w for w in r["joint"].values() if w >= FLOOR)
        lines += ["| " + " | ".join(["—"] * len(r["shells"]))
                  + f" | below {FLOOR:g} | {1.0 - shown:.2e} |", ""]
        p0, p1, p2 = r["p_term"]
        lines += [f"**Where the 7s holes go.** Of the {1.0 - p2:.6f} not doubly "
                  "occupied, " + (f"{p1 / (p0 + p1):.4f} is a SINGLE promotion "
                                 f"(p = {p1:.6f}) and {p0 / (p0 + p1):.4f} a "
                                 f"DOUBLE (p = {p0:.6f})." if p0 + p1 >= FLOOR
                                 else "none lies above the floor."), ""]
        for k, label, p in ((1, "one 7s hole", p1), (0, "two 7s holes", p0)):
            if p < FLOOR:
                lines.append(f"- Given {label} (p = {p:.2e}): no sector above {FLOOR:g}.")
                continue
            channels, rest = _given(r["joint"], r["shells"], k)
            lines.append(f"- Given {label} (p = {p:.6f}): "
                         + "; ".join(f"{key} with {v:.4f}" for key, v in channels.items())
                         + (f"; all other sectors {rest:.2e}." if rest > FLOOR else "."))
        lines.append("")
    lines.append("A rotation-closed term gives every component the same law "
                 "(N_7s is a rotational scalar); the spread column is that "
                 "closure, measured.  The law is invariant under any rotation "
                 "within a shell.")
    return "\n".join(lines) + "\n"


def main(argv=None) -> int:
    """The command line: the sectors of a run's certified states.

    Parameters
    ----------
    argv : the arguments (default: ``sys.argv[1:]``).

    Returns
    -------
    The exit status.

    Raises
    ------
    ValueError : the store beside the dumps does not validate.
    """
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--output-prefix", default=None,
                   help="the run's output stem (default: the canonical run)")
    p.add_argument("--states", nargs="+", default=list(read.STATES),
                   choices=list(read.STATES),
                   help="the dumped states to read (default: all)")
    a = p.parse_args(argv)
    stem = a.output_prefix if a.output_prefix is not None else read.OUT / read.CANONICAL
    store = json.loads(Path(f"{stem}.json").read_text())
    read.validate_store(store["meta"], store["records"])    # certified only
    records = {r["state"]: r for r in store["records"]}
    sub = read.Substrate.load()
    t0 = time.time()
    results = []
    for tag in a.states:
        if tag not in records or records[tag]["frozen"]:
            p.error(f"{tag} is not an optimized state of the store")
        record = records[tag]
        n_stored = (None if 0 not in map(int, record["electrons_per_l"])
                    else record["electrons_per_l"].get("0", record["electrons_per_l"].get(0)))
        results.append(state_sectors(sub, tag, a.output_prefix, n_stored=n_stored))
        print(f"  {tag}: " + ("no active s column" if not results[-1]["active_s"]
                               else "p(7s^0, 7s^1, 7s^2) = "
                               + ", ".join(f"{x:.6f}" for x in results[-1]["p_term"])),
              flush=True)
    text = report(results, store["meta"])
    Path(f"{stem}.sectors.md").write_text(text)
    Path(f"{stem}.sectors.json").write_text(json.dumps(
        {"meta": {k: store["meta"][k] for k in ("when", "pyscf", "run_digest", "code_digest")},
         "states": results}, indent=1) + "\n")
    print(f"  written {stem}.sectors.md and .json; {time.time() - t0:.0f} s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
