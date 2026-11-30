"""The term-resolved (6,13) question: 5L (the atom's ground term)
against the L = 9 septet (7M) that the table's 17-root rows average --
three sections, ``--sections`` choosing them.  Printed only (no store
writes).

``terms``  Every declared term at its own constrained state average
           (the radial mask, the core frozen), from three starts: the
           (6,13)@r1 window, the (6,13)m window (the converged (4,12)m
           base beside the reference's 7s pair) and the as-built window;
           then the two 5L configurations of the base window itself.
           A term is its (<L^2>, <S^2>); two configurations of one term
           are two of its levels.  Per run: the ensemble energy, the
           level the tracking ENDS on (a fresh solve of the converged
           window pictures the term's roots at the tracked energy), the
           configuration (electrons per l), root 0 priced.
``path``   The free route on (6,13)@r1, PySCF-direct: the state average
           of the lowest 17 roots and the single root, the tracked
           roots metered at every macro cycle; each converged window's
           composition and its own frozen spectrum.
``r1``     The @r1 radials against the natural radials of the two 5L
           configurations of the base window: the principal cosines of
           their f and d blocks.

In sector (5,1) (Ms = 2) a term has its 2L+1 M_L components and only
S >= 2 terms appear.

Run from the repo root -- one section per process, each to its own log:
    OMP_NUM_THREADS=32 python scripts/probes/probe_u14e_terms_6_13.py --sections terms \\
        | tee logs/probe_u14e_terms_6_13_terms.log
"""

import argparse
import re
import sys
import time
import warnings
from collections import Counter
from contextlib import contextmanager
from itertools import combinations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "u14e"))

warnings.simplefilter("ignore")

import numpy as np  # noqa: E402
from pyscf import fci, mcscf  # noqa: E402

from atomterm.core import purified_core_orbitals  # noqa: E402
from atomterm.detbasis import sector_dimension  # noqa: E402
from atomterm.windows import build_full_mo, occupied_core_idx, shell_weights  # noqa: E402

from vv import cases as ladder  # noqa: E402
from vv.meters import Meters  # noqa: E402
from vv.pricing import partition_as_solved, price_pyscf, resorted  # noqa: E402
from vv.reference import Substrate, rohf_energy  # noqa: E402
import vv.routes as routes  # noqa: E402
from vv.routes import radial_sa, term_levels  # noqa: E402
from vv.windows import ActiveSpace, Built, lm_labels, orthogonalize, pair_mo  # noqa: E402

SECTOR_6 = (5, 1)
SPECTRUM = 300         # the frozen spectrum's root count
FIRST = 10             # the levels of it printed besides the declared terms'
BUDGET = {"max_cycle_macro": 60}   # per state average (the conv cell shows the cap)
CLUSTER = 0.05         # mEh: roots closer than this share a displayed level
CM = 219474.6313705    # cm^-1 per Eh
# the declared terms of the (6,13) windows
TERMS = {"5L": ("5L (L = 8, S = 2)", (72.0, 6.0), 17),
         "7M": ("7M (L = 9, S = 3)", (90.0, 12.0), 19),
         "7L": ("7L (L = 8, S = 3)", (72.0, 12.0), 17)}
KEEP = {t[1] for t in TERMS.values()}
L5 = (ladder.L2_TERM, ladder.S2_QUINTET)      # the base window's term

_SUB = None
E_ROHF = None


# ------------------------------------------------------------ the display

def electrons(states, labels) -> dict:
    """The ensemble's electrons per l: the mean active 1-RDM's diagonal,
    summed over the columns of each l."""
    dm = sum(fci.direct_spin1.make_rdm1(st.ci, st.ncas, st.nelecas)
             for st in states) / len(states)
    d = np.real(np.diag(dm))
    keys = [lab[0] if lab else -1 for lab in labels]
    return {l: float(sum(d[k] for k, key in enumerate(keys) if key == l))
            for l in sorted(set(keys))}


def config_text(config) -> str:
    return " ".join(f"{'spdfghik'[l] if l >= 0 else '?'} {x:.2f}"
                    for l, x in config.items())


def head(states, meters, labels, keep, first) -> None:
    """The solved roots grouped into levels (neighbours within
    ``CLUSTER``): the first ``first`` and every one whose (<L^2>, <S^2>)
    is in ``keep``."""
    groups = []
    for k, st in enumerate(states):
        if groups and (st.e_ref - states[groups[-1][-1]].e_ref) * 1e3 <= CLUSTER:
            groups[-1].append(k)
        else:
            groups.append([k])
    for j, g in enumerate(groups):
        sig = (round(meters[g[0]][0], 1), round(meters[g[0]][1], 1))
        if j >= first and sig not in keep:
            continue
        e = np.array([states[k].e_ref for k in g])
        l2 = [meters[k][0] for k in g]
        s2 = [meters[k][1] for k in g]
        print(f"    roots {g[0]:4d}..{g[-1]:4d} ({len(g):2d}): "
              f"{(e.mean() - E_ROHF) * 1e3:+9.3f} mEh  spread "
              f"{(e.max() - e.min()) * 1e3:.4f} | <L2> {min(l2):8.4f}"
              f"..{max(l2):8.4f} <S2> {min(s2):.1f}..{max(s2):.1f} | "
              f"{config_text(electrons([states[k] for k in g], labels))}",
              flush=True)


def phases() -> None:
    """Print the duration of every step of a constrained state average
    (the route's own steps, timed here)."""
    for name in ("lm_basis", "term_seed", "constrained_casscf", "_readout",
                 "_tracked_level", "_cold"):
        real = getattr(routes, name)

        def timed(*a, _real=real, _name=name, **k):
            t0 = time.time()
            out = _real(*a, **k)
            extra = f" ({len(out[0])} roots)" if _name == "_cold" else ""
            print(f"      [{_name}] {time.time() - t0:.0f} s{extra}", flush=True)
            return out

        setattr(routes, name, timed)


@contextmanager
def wide_seeds(space, width):
    """Inside the block the seed's first cold solve of the START window
    is already the spectrum's width -- one solve instead of the doubling
    schedule; every other solve is untouched."""
    real = routes._cold

    def cold(sub, sp, mo, nroots):
        return real(sub, sp, mo, max(nroots, width) if mo is space.mo else nroots)

    routes._cold = cold
    try:
        yield
    finally:
        routes._cold = real


# ------------------------------------------------------------ the terms

def run_term(name, term, nroots, level, strict, space, labels, price) -> object:
    """One constrained state average, seeded on the term's ``level``-th
    level; None when the route refuses it."""
    t0 = time.time()
    try:
        sol = radial_sa(_SUB, space, term, nroots, budget=BUDGET, level=level,
                        strict=strict)
    except ValueError as err:
        print(f"  [refused] {name}, level {level}: {err}", flush=True)
        return None
    c = sol.certificate
    e = np.array([st.e_ref for st in sol.states])
    dev = max(routes._dev(m, term) for m in sol.meters())
    below = c["level_below"]
    gaps = (f"below {'none (the lowest)' if np.isnan(below) else format(below, '.3f') + ' mEh'}"
            f", above {'none in the fresh solve' if np.isnan(c['level_gap']) else format(c['level_gap'], '.3f') + ' mEh'}")
    print(f"  [seeded on level {level}{', strict' if strict else ''}] {sol.conv} "
          f"in {time.time() - t0:.0f} s | ensemble {sol.ensemble:.8f} Eh = "
          f"{(sol.ensemble - E_ROHF) * 1e3:+.3f} mEh vs ROHF | {sol.nroots} "
          f"roots, spread {(e.max() - e.min()) * 1e3:.2e} mEh, max term "
          f"deviation {dev:.1e}", flush=True)
    pic = c["level_picture"]
    ended = (f"the term's level no. {c['level_tracked']}" if c["level_tracked"]
             is not None else "NO complete level of the term")
    detail = ("" if strict else
              f" ({len(pic)} roots of the term within {routes.NEAR_TOL:g} mEh "
              f"of the tracked energy: dE {min(x[0] for x in pic):+.4f}.."
              f"{max(x[0] for x in pic):+.4f} mEh, <L2> "
              f"{min(x[1] for x in pic):.4f}..{max(x[1] for x in pic):.4f}, "
              f"<S2> {min(x[2] for x in pic):.4f}..{max(x[2] for x in pic):.4f})"
              if pic else " (no root of the term there)")
    print(f"      the tracking ended on {ended} of the converged window"
          f"{detail}; its gaps: {gaps}; window closure {c['closure']:.1e}; "
          f"core leak {c['core_leak']:.1e}; orbitals {c['ortho']:.1e}; "
          f"eigenpairs {c['residual']:.1e}", flush=True)
    cfg = electrons(list(sol.states), labels)
    print(f"      the ensemble's electrons: {config_text(cfg)}", flush=True)
    if price:
        st0 = sol.states[0]
        t1 = time.time()
        e2 = price_pyscf(st0)
        with partition_as_solved():
            e2s = price_pyscf(st0)
        static = (st0.e_ref - E_ROHF) * 1e3
        print(f"      root 0 priced ({time.time() - t1:.0f} s; "
              f"{resorted(st0)} empty active orbital(s) by PySCF's count): "
              f"static {static:+.3f} | E(2) {e2 * 1e3:+.3f} (as solved "
              f"{e2s * 1e3:+.3f}) | total {static + e2 * 1e3:+.3f} (as "
              f"solved {static + e2s * 1e3:+.3f}) mEh", flush=True)
    return sol


def start_m(sub) -> Built:
    """The (6,13)m window: the minimal family's base (the converged
    (4,12)m active block) beside the reference's closed s pair -- its
    pure-s sector -- on the purified 4-pair core; sector (5,1)."""
    mol, mf = sub.mol, sub.mf
    base = ladder.converged_base(sub)
    ncore = ladder.core_pairs(sub, SECTOR_6)
    core = purified_core_orbitals(mol, mf, ncore)[0]
    s = mf.get_ovlp()
    labels = [lab.split()[-1] for lab in mol.ao_labels()]
    s_rows = [i for i, lab in enumerate(labels) if re.fullmatch(r"\d+s", lab)]
    _j, v = pair_mo(mol, mf, ncore)
    v = np.asarray(v, dtype=float)
    pure = np.zeros_like(v)
    pure[s_rows] = v[s_rows]
    pure /= np.sqrt(float(pure @ s @ pure))
    act = base.space.active
    pair = orthogonalize(pure[:, None], act, s)
    mo = build_full_mo(mf, occupied_core_idx(mf, ncore), np.hstack([act, pair]),
                      c_core=core)
    report = tuple(base.report) + (
        f"s channel: the reference's closed s pair (occupied column {_j}, "
        f"occ {mf.mo_occ[_j]:.1f}), its pure-s sector; the base's "
        f"{act.shape[1]} columns beside it; {ncore} core pairs",)
    return Built(ActiveSpace(mo, ncore, act.shape[1] + 1, SECTOR_6), report)


# per start: the (term, seed level) pairs tracked there
STARTS = (
    ("(6,13)@r1", lambda sub: ladder.CASES["(6,13)@r1"].window(sub),
     (("5L", 0), ("5L", 1), ("7M", 0), ("7L", 0))),
    ("(6,13)m [the converged (4,12)m base + the 7s pair]", start_m,
     (("5L", 0), ("5L", 1), ("7M", 0))),
    ("(6,13) as built", lambda sub: ladder.CASES["(6,13)"].window(sub),
     (("5L", 0),)),
)


def terms_section(sub) -> None:
    summary = []
    for wname, build, plan in STARTS:
        print(f"\n===== the start {wname} =====", flush=True)
        built = build(sub)
        for line in built.report:
            print(f"  {line}", flush=True)
        space = built.space
        labels = lm_labels(sub.mol, sub.mf.get_ovlp(), space.active)
        width = min(SPECTRUM, sector_dimension(space.ncas, *space.sector))
        with wide_seeds(space, width):
            t = time.time()
            states, meters = routes._cold(sub, space, space.mo, width)
            print(f"  the frozen window: {space.ncas} active columns on "
                  f"{space.ncore} core pairs, sector {space.sector} "
                  f"({sector_dimension(space.ncas, *space.sector)} determinants); "
                  f"its lowest {width} roots ({time.time() - t:.0f} s):",
                  flush=True)
            head(states, meters, labels, KEEP, FIRST)
            for key, level in plan:
                name, term, nroots = TERMS[key]
                found = [c for c in term_levels(states, meters, term, nroots)
                         if len(c) == nroots]
                where = (f"its level no. {level} at roots "
                         f"{found[level][0]}..{found[level][-1]}" if len(found) > level
                         else "above the solved roots -- the seed deepens to it")
                print(f"\n  === {name}, {where} =====", flush=True)
                sol = run_term(name, term, nroots, level, False, space, labels,
                               True)
                if sol is not None:
                    summary.append((wname, name, level, sol.ensemble,
                                    electrons(list(sol.states), labels)))
    summary += base_terms(sub)
    print("\n===== the ensembles side by side (mEh vs ROHF; each line's "
          "spread against its lowest) =====", flush=True)
    by = {}
    for wname, name, level, e, cfg in summary:
        by.setdefault((name, level), []).append((wname, e, cfg))
    for (name, level), rows in by.items():
        print(f"  {name}, seeded on level {level}:", flush=True)
        best = min(r[1] for r in rows)
        for wname, e, cfg in rows:
            print(f"    {wname[:52]:52s} {(e - E_ROHF) * 1e3:+9.3f} mEh "
                  f"(+{(e - best) * 1e3:.3f}) | {config_text(cfg)}", flush=True)
    print("\n===== experiment (NIST Handbook, U I; cm^-1) =====\n"
          "  5f^3 6d 7s^2 5L: J = 6..10 at 0, 3800.829, 7645.645, "
          "11308.153, 14845.326 (barycenter 8395.1); the ground term\n"
          "  5f^3 6d^2 7s 7M: J = 6 at 6249.029, J = 7 at 8118.632 (the "
          "handbook lists no further 7M level)\n"
          "  (1 mEh = %.1f cm^-1 = %.5f eV)" % (CM / 1e3, 27.211386 / 1e3),
          flush=True)


def base_terms(sub) -> list:
    """The base window (4 electrons): the two 5L configurations, each at
    its own constrained optimum."""
    print("\n===== the base window (4,12)m: the 5L term's levels =====",
          flush=True)
    built = ladder.CASES["(4,12)m"].window(sub)
    space = built.space
    labels = lm_labels(sub.mol, sub.mf.get_ovlp(), space.active)
    dim = sector_dimension(space.ncas, *space.sector)
    states, meters = routes._cold(sub, space, space.mo, dim)
    print(f"  the frozen window ({dim} determinants -- all solved):",
          flush=True)
    head(states, meters, labels, {L5}, 0)
    complete = [c for c in term_levels(states, meters, L5, ladder.NROOTS)
                if len(c) == ladder.NROOTS]
    print(f"  complete 5L levels: {len(complete)}", flush=True)
    out = []
    for level in range(min(2, len(complete))):
        sol = run_term("5L (L = 8, S = 2)", L5, ladder.NROOTS, level,
                       level == 0, space, labels, True)
        if sol is not None:
            out.append(("(4,12)m base, 4 electrons", "5L (L = 8, S = 2)",
                        level, sol.ensemble,
                        electrons(list(sol.states), labels)))
    return out


# ------------------------------------------------------------- the free path

def free_path(sub, nroots) -> None:
    """PySCF-direct on the frozen (6,13)@r1 window: the state average of
    the lowest ``nroots`` roots (None: the single root), the tracked
    roots metered at the end of every macro cycle; then the converged
    window's composition and its own frozen spectrum."""
    space = ladder.CASES["(6,13)@r1"].window(sub).space
    ncore, ncas = space.ncore, space.ncas
    label = (f"the state average of the lowest {nroots} roots" if nroots
             else "the single root")
    print(f"\n===== the free route on (6,13)@r1: {label} =====", flush=True)
    mc = mcscf.CASSCF(sub.mf, ncas, space.sector)
    mc.conv_tol = 1e-7
    for k, v in routes.BUDGET.items():
        setattr(mc, k, v)
    seen = {"imacro": 0}

    def cb(envs):
        if "max_offdiag_u" not in envs:          # the macro cycle's end
            return
        m = int(envs.get("imacro", 0))
        if m <= seen["imacro"]:
            return
        seen["imacro"] = m
        mo = np.asarray(envs["mo"])
        ci = envs["fcivec"]
        ci = list(ci) if isinstance(ci, (list, tuple)) else [np.asarray(ci)]
        meter = Meters(sub.mol, mo[:, ncore:ncore + ncas], space.sector)
        hist = Counter(tuple(round(x, 1) for x in meter.of(c)) for c in ci)
        etot = np.atleast_1d(np.asarray(envs["e_tot"], dtype=float)).ravel()
        print(f"    macro cycle {m:3d}: e_tot {(etot.mean() - E_ROHF) * 1e3:+9.3f} mEh"
              f" (spread {(etot.max() - etot.min()) * 1e3:7.3f}) | the "
              "tracked roots: "
              + ", ".join(f"{n} x (<L2> {a:g}, <S2> {b:g})"
                          for (a, b), n in sorted(hist.items())), flush=True)

    mc.callback = cb
    if nroots:
        mc.state_average_([1.0 / nroots] * nroots)
    t0 = time.time()
    mc.kernel(space.mo)
    print(f"  converged: {bool(mc.converged)}; {seen['imacro']} macro cycles "
          f"({time.time() - t0:.0f} s)", flush=True)
    mo = np.asarray(mc.mo_coeff)
    ci = list(mc.ci) if isinstance(mc.ci, (list, tuple)) else [np.asarray(mc.ci)]
    cas = routes._readout(sub.mf, space, mo, len(ci), ci0=[np.asarray(c) for c in ci])
    states = [routes.State(cas, k) for k in range(len(ci))]
    meter = Meters(sub.mol, mo[:, ncore:ncore + ncas], space.sector)
    meters = [meter.of(st.ci) for st in states]
    labels = lm_labels(sub.mol, sub.mf.get_ovlp(), mo[:, ncore:ncore + ncas])
    _l, w = shell_weights(sub.mol, mo[:, ncore:ncore + ncas], sub.mf.get_ovlp())
    print(f"  the converged window's columns by dominant l (the weight): "
          + " ".join(f"{'spdfg'[int(np.argmax(row))]}({np.max(row):.2f})"
                     for row in w), flush=True)
    print(f"  the tracked set in that window ({len(states)} root(s)):",
          flush=True)
    head(states, meters, labels, set(), len(states))
    print(f"  its electrons: {config_text(electrons(states, labels))}",
          flush=True)
    fresh, fmeters = routes._cold(sub, space, mo, 60)
    print(f"  the converged window's own frozen spectrum (its lowest "
          f"{len(fresh)} roots):", flush=True)
    head(fresh, fmeters, labels, KEEP, FIRST)


def path_section(sub) -> None:
    free_path(sub, 17)
    free_path(sub, None)


# ------------------------------------------------------------------ the @r1

def r1_section(sub) -> None:
    """The @r1 window's f and d blocks against those of the two 5L
    configurations' own optima in the base window."""
    s = sub.mf.get_ovlp()
    key = ladder.CASES["(4,12)@r1"].window(sub).space
    base = ladder.CASES["(4,12)m"].window(sub).space
    print("\n===== the @r1 radial against the natural radials =====", flush=True)
    print(f"  the @r1 window's frozen ground and the base's:", flush=True)
    for name, sp in (("@r1, the key window", key), ("(4,12)m, the converged base", base)):
        states, meters = routes._cold(sub, sp, sp.mo, 17)
        head(states, meters, lm_labels(sub.mol, s, sp.active), {L5}, 2)
    blocks = [("@r1", key.active)]
    for level, name in ((0, "5L of 5f^3 6d, its own optimum"),
                        (1, "5L of 5f^2 6d^2, its own optimum")):
        try:
            sol = radial_sa(sub, base, L5, ladder.NROOTS, level=level,
                            strict=level == 0)
        except ValueError as err:
            print(f"  [refused] {name}: {err}", flush=True)
            continue
        labels = lm_labels(sub.mol, s, sol.states[0].active)
        print(f"  {name}: ensemble {(sol.ensemble - E_ROHF) * 1e3:+.3f} mEh | "
              f"{config_text(electrons(list(sol.states), labels))}", flush=True)
        blocks.append((name, sol.states[0].active))
    cut = []
    for name, cols in blocks:
        lab = lm_labels(sub.mol, s, cols)
        cut.append((name, {l: cols[:, [k for k, x in enumerate(lab)
                                       if x and x[0] == l]] for l in (3, 2)}))
    for (na, a), (nb, b) in combinations(cut, 2):
        for l, letter in ((3, "f"), (2, "d")):
            cos = np.linalg.svd(a[l].T @ s @ b[l], compute_uv=False)
            print(f"  {letter} block, {na} vs {nb}: principal cosines "
                  f"{np.round(cos, 4).tolist()} (mean {cos.mean():.4f})",
                  flush=True)


def main(argv=None) -> int:
    global _SUB, E_ROHF
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--sections", nargs="+", default=["terms", "path", "r1"],
                   choices=["terms", "path", "r1"])
    args = p.parse_args(argv)
    _SUB = Substrate.load()
    E_ROHF = rohf_energy()
    phases()
    for section in args.sections:
        {"terms": terms_section, "path": path_section, "r1": r1_section}[section](_SUB)
    return 0


if __name__ == "__main__":
    sys.exit(main())
