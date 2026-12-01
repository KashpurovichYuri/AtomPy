"""The term-resolved (6,13) question: 5L (the atom's ground term)
against the L = 9 septet (7M) that the table's 17-root rows average --
five sections, ``--sections`` choosing them.  Printed only (no store
writes).

``survey`` The start windows built and certified (composition, closure,
           sector, the model chemistry) and the path section's machinery
           smoked on the frozen base window -- the cheap pre-flight; the
           ``terms`` section begins with it.
``terms``  Every declared term at its own constrained state average
           (the radial mask, the core frozen) from three starts -- the
           (6,13)m window (the converged (4,12)m base beside the
           reference's 7s pair), (6,13)@r1 and the as-built window --
           after the two 5L levels of the base window itself.  A term
           is its (<L^2>, <S^2>); two configurations of one term are
           two of its levels.  Per run: the ensemble energy, the
           tracked roots' own meters, where the tracking ENDS (a fresh
           solve of the converged window pictures the term's level
           there), the electrons per l, the converged window's own
           spectrum, root 0 priced.  Last, the radials: every converged
           block against its start's, against the (6,13)@r1 window's
           and against the base's ground block (the mean principal
           cosine of each l block).
``path``   The free route on (6,13)@r1, PySCF-direct: the state average
           of the lowest 17 roots and the single root, metered at the
           end of every macro cycle; each converged window's
           composition and its own frozen spectrum.
``spectrum`` The four start windows frozen -- (4,12)m, (6,13)m,
            (6,13)@r1 and the as-built (6,13) -- each solved COLD over
            its whole sector (a dense diagonalization; no warm start,
            no penalty): per level E, spread, count, <L^2>, <S^2>, the
            variances of both, the parity, the electrons per l and the
            leading configuration's weight -- the independent spectrum
            the held runs are certified against.
``held``    The ground term's parent, 5L of 5f^3 6d 7s^2, held by its
            SPIN at its own orbital optimum in the six-electron window
            (``radial_sa(spin=2)``, keyed (72, 6, -1)): first the base
            ``(4,12)m`` (nothing to hold: it must reproduce the
            table's row); then the parent from three windows --
            ``(6,13)m``, 7M's own and the even 5L's (each rebuilt by
            its own constrained run and restarted through the active
            block) -- and one repeat of the first (the run-to-run
            wobble).  Per run: the ensemble, closure, spread, the
            tracked roots' meters, parity and purity, the electrons
            per l, ``foreign_below`` (the other-spin roots under the
            level), root 0 priced as solved and in PySCF's partition;
            last, every complete declared level of the parent's own
            window priced inside it.
``ground`` The ground term's parent, 5L of 5f^3 6d 7s^2, from the one
           window where it is the lowest level -- the converged window
           of the 5f^2 6d^2 7s^2 5L: a start that needs no excited-level
           tracking.  Every complete declared level of that window, of
           the window the chained start converges to and of the 7M
           window is priced inside its window (root 0, as solved).

A term seeded on a level the window does not keep may be tracked into
a lower one -- the run reports where the tracking ENDS and the
electrons it ended with; such an ensemble is the lower term's, not the
seed's.

Reading rules the probe holds itself to.  Electrons per l are
gauge-invariant inside the active span (``Tr[rho_l S_l]`` of the 1-RDM
in the AO basis), so they mean the same thing on an lm-pure window and
on a free optimizer's mixed columns.  The macro cycle's end in the
callback is flagged by the optimizer's own orbital rotation
(``rotate_mo`` is called once per macro cycle, right before that
callback; ``max_offdiag_u`` cannot flag it -- PySCF binds it only after
the first cycle, so it is present at every later micro-iteration
callback, where the orbitals are stale against the CI vectors).  No
cold solve exceeds ``DEPTH_CAP`` roots (the meters are per root): the
seed search refuses beyond it, the trap check stops there and its
solution is kept.

In sector (5,1) (Ms = 2) a term has its 2L+1 M_L components and only
S >= 2 terms appear.

A level's name in ``spectrum`` and ``held`` is read off its meters:
<L^2> -> L, <S^2> -> 2S+1, the parity -> the degree sign (odd).  The
variances are 0 for a pure component and positive for a mixture -- the
expectations alone can be hit exactly by one (5L of 5f^2 6d^2 7s^2 and
5L of 5f^3 6d 7s^2 share (72, 6): the parity tells them apart).  The
leading configuration is the electrons-per-l sector (n_f, n_d, n_s)
carrying the most weight; its weight is summed over that sector's
determinants.

Run from the repo root -- one section per process, each to its own log:
    OMP_NUM_THREADS=32 python scripts/probes/probe_u14e_terms_6_13.py --sections terms \\\\
        | tee logs/probe_u14e_terms_6_13_terms.log
"""

import argparse
import sys
import time
import traceback
import warnings
from collections import Counter
from contextlib import contextmanager
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "u14e"))

warnings.simplefilter("ignore")

import numpy as np  # noqa: E402
from pyscf import fci, mcscf  # noqa: E402
from pyscf.fci import cistring  # noqa: E402

from atomterm.core import purified_core_orbitals  # noqa: E402
from atomterm.detbasis import determinant_basis, sector_dimension  # noqa: E402
from atomterm.operators import ci_in_detbasis_order  # noqa: E402
from atomterm.windows import (build_full_mo, lm_sectors, occupied_core_idx,  # noqa: E402
                              shell_weights)

from vv import cases as ladder  # noqa: E402
from vv.meters import Meters  # noqa: E402
from vv.pricing import partition_as_solved, price_pyscf, resorted  # noqa: E402
from vv.reference import Substrate, rohf_energy  # noqa: E402
import vv.routes as routes  # noqa: E402
from vv.routes import radial_sa, term_levels  # noqa: E402
from vv.windows import (ActiveSpace, Built, lm_labels, orthogonalize,  # noqa: E402
                        orthonormalize, pair_mo)

SECTOR_6 = (5, 1)
SPECTRUM = 300         # the frozen spectrum's root count per start window
OWN = 120              # roots of a converged window's own spectrum
FREE_FIRST = 25        # levels of a free window's spectrum printed
DEPTH_CAP = 1600       # roots: no cold solve goes deeper
SEED_WIDTH = 19 + routes.SEED_MARGIN   # the library's widest first seed solve
FIRST = 12             # the levels of a start window's spectrum printed
                      # besides the declared terms'
BUDGET = {"max_cycle_macro": 60}   # per constrained state average
PATH_CYCLES = 200      # the free routes' macro-cycle cap (the library's)
CLUSTER = 0.05         # mEh: roots closer than this share a displayed level
CM = 219474.6313705    # cm^-1 per Eh
# the declared terms of the (6,13) windows
TERMS = {"5L": ("5L (L = 8, S = 2)", (72.0, 6.0), 17),
         "7M": ("7M (L = 9, S = 3)", (90.0, 12.0), 19),
         "7L": ("7L (L = 8, S = 3)", (72.0, 12.0), 17)}
KEEP = {t[1] for t in TERMS.values()}
L5 = (ladder.L2_TERM, ladder.S2_QUINTET)      # the base window's term
NAME5 = "5L (L = 8, S = 2)"

_SUB = None
E_ROHF = None
DEPTH = {"hit": None}   # the trap check's last stop at the depth cap


# ------------------------------------------------------------ the display

def shell_rows(mol) -> dict:
    """The AO rows of each l: the (l, member) sectors joined by l."""
    rows = {}
    for (l, _member), idx in lm_sectors(mol).items():
        rows.setdefault(l, []).extend(idx)
    return {l: sorted(idx) for l, idx in rows.items()}


def populations(active, dms, s, rows) -> dict:
    """The electrons per l of the mean 1-RDM given in the active column
    basis -- gauge-invariant inside the active span: ``Tr[rho_l S_l]``
    with ``rho = C D C^T`` (for lm-pure columns, the diagonal sum over
    the l columns)."""
    rho = active @ (sum(dms) / len(dms)) @ active.T
    return {l: float(np.real(np.trace(rho[np.ix_(idx, idx)]
                                         @ s[np.ix_(idx, idx)])))
            for l, idx in rows.items()}


def state_populations(states, s, rows) -> dict:
    """:func:`populations` of the states' ensemble (one orbital set)."""
    return populations(states[0].active, [
        fci.direct_spin1.make_rdm1(st.ci, st.ncas, st.nelecas)
        for st in states], s, rows)


def config_text(config) -> str:
    return " ".join(f"{'spdfgh'[l]} {x:.2f}" for l, x in config.items())


def meter(mol, active, sector, ci) -> list:
    """``(<L^2>, <S^2>)`` per CI vector -- one Meters build for the set."""
    m = Meters(mol, active, sector)
    return [m.of(c) for c in ci]


def hist_text(meters) -> str:
    """A meter list as ``count x (<L^2>, <S^2>)``."""
    return ", ".join(f"{n} x ({a:.4f}, {b:.4f})" for (a, b), n in sorted(
        Counter((round(x[0], 4), round(x[1], 4)) for x in meters).items()))


def head(states, meters, s, rows, keep, first) -> None:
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
        print(f"    level {j:4d}, roots {g[0]:4d}..{g[-1]:4d} ({len(g):2d}): "
              f"{(e.mean() - E_ROHF) * 1e3:+9.3f} mEh  spread "
              f"{(e.max() - e.min()) * 1e3:.4f} | <L2> {min(l2):8.4f}"
              f"..{max(l2):8.4f} <S2> {min(s2):.1f}..{max(s2):.1f} | "
              f"{config_text(state_populations([states[k] for k in g], s, rows))}",
              flush=True)


def cosines(sub, a, b) -> str:
    """Two lm-pure active blocks against each other: the mean principal
    cosine of the f and the d block, and of the s column (per l; the
    blocks' widths must agree)."""
    s = sub.mf.get_ovlp()
    out = []
    for l, letter in ((3, "f"), (2, "d"), (0, "s")):
        cols = []
        for block in (a, b):
            lab = lm_labels(sub.mol, s, block)
            cols.append(block[:, [k for k, x in enumerate(lab)
                                  if x and x[0] == l]])
        if cols[0].shape[1] != cols[1].shape[1] or not cols[0].shape[1]:
            out.append(f"{letter} --")
            continue
        val = np.linalg.svd(cols[0].T @ s @ cols[1], compute_uv=False)
        out.append(f"{letter} {val.mean():.4f}")
    return " ".join(out)


def spectrum(sub, space, mo, nroots, title, keep=KEEP, first=FIRST,
             tracked=()) -> tuple:
    """One fresh exact solve of the sector (the route's own cold readout)
    in the window whose [core | active] is ``mo``'s: its lowest
    ``nroots`` roots printed as levels.  Returns ``(states, meters, the
    meters of ``tracked``)`` -- the tracked states were solved in the
    same orbitals, so one meter build serves both."""
    mol, mf = sub.mol, sub.mf
    nroots = min(nroots, sector_dimension(space.ncas, *space.sector))
    t0 = time.time()
    mo = orthonormalize(mo, mf.get_ovlp(), space.ncore, space.ncas)
    win = ActiveSpace(mo, space.ncore, space.ncas, space.sector)
    cas = routes._readout(mf, win, mo, nroots, exact=True)
    states = [routes.State(cas, k) for k in range(nroots)]
    m = Meters(mol, win.active, win.sector)
    meters = [m.of(st.ci) for st in states]
    own = [m.of(st.ci) for st in tracked]
    print(f"  {title} ({len(states)} roots, {time.time() - t0:.0f} s):",
          flush=True)
    head(states, meters, mf.get_ovlp(), shell_rows(mol), keep, first)
    return states, meters, own


def phases() -> None:
    """Print the duration of every step of a constrained state average
    (the route's own steps, timed here)."""
    for name in ("lm_basis", "term_seed", "constrained_casscf", "_readout",
                 "_cold_enough", "_trap"):
        real = getattr(routes, name)

        def timed(*a, _real=real, _name=name, **k):
            t0 = time.time()
            out = _real(*a, **k)
            print(f"      [{_name}] {time.time() - t0:.0f} s", flush=True)
            return out

        setattr(routes, name, timed)


# ------------------------------------------------------------- the depth cap

class DepthCap(ValueError):
    """A cold solve would exceed the probe's depth cap."""


@contextmanager
def capped(cap=DEPTH_CAP, wide=None):
    """Inside the block no cold solve exceeds ``cap`` roots.  The seed
    search of a start window refuses beyond it; the trap check of a
    converged window stops there and its solution is kept (``DEPTH``
    says so).  ``wide`` = (space, width): the schedule of the START
    window's solves is rescaled to start at ``width`` roots -- its
    spectrum was read there -- (``width``, ``2 width``, ...), the
    library's doubling otherwise."""
    real_cold = routes._cold
    real_enough, real_trap = routes._cold_enough, routes._trap

    def cold(sub, sp, mo, nroots, parity=False):
        if wide is not None and mo is wide[0].mo:
            # the library's schedule n0, 2 n0, ... (n0 = the term's roots
            # + its margin) becomes width, 2 width, ...
            nroots = nroots * wide[1] // SEED_WIDTH
        if nroots > cap:
            raise DepthCap(f"a cold solve of {nroots} roots is beyond the "
                           f"depth cap of {cap}")
        return real_cold(sub, sp, mo, nroots, parity=parity)

    def enough(*a, **k):
        try:
            return real_enough(*a, **k)
        except DepthCap as err:
            DEPTH["hit"] = str(err)
            return [], []                 # the trap check has nothing to read

    def trap(states, *a, **k):
        if not states:
            return {"below": float("nan"), "above": float("nan"),
                    "which": None, "picture": (), "foreign_below": None}
        return real_trap(states, *a, **k)

    routes._cold, routes._cold_enough, routes._trap = cold, enough, trap
    try:
        yield
    finally:
        routes._cold, routes._cold_enough, routes._trap = (
            real_cold, real_enough, real_trap)


# ------------------------------------------------------------ the terms

def run_term(name, term, nroots, level, space, budget=BUDGET,
             own=OWN, spin=None, certified=False) -> object:
    """One constrained state average, seeded on the term's ``level``-th
    level of the frozen window; its record, or None when the route
    refuses it.  The record: the term, the seed level, the conv cell,
    the ensemble's dE (mEh) and electrons, where the tracking ended,
    root 0's E(2) as solved (mEh), the converged active block."""
    t0 = time.time()
    DEPTH["hit"] = None
    try:
        sol = radial_sa(_SUB, space, term, nroots, budget=budget, level=level,
                        strict=False, spin=spin)
    except ValueError as err:
        print(f"  [refused] {name}, level {level}: {err}", flush=True)
        return None
    except Exception:                      # reported, never masked
        print(f"  [failed] {name}, level {level}:\n{traceback.format_exc()}",
              flush=True)
        return None
    c = sol.certificate
    s = _SUB.mf.get_ovlp()
    rows = shell_rows(_SUB.mol)
    e = np.array([st.e_ref for st in sol.states])
    d_e = (sol.ensemble - E_ROHF) * 1e3
    print(f"  [{name}, seeded on level {level}] {sol.conv} in "
          f"{time.time() - t0:.0f} s | ensemble {sol.ensemble:.8f} Eh = "
          f"{d_e:+.3f} mEh vs ROHF | {sol.nroots} roots, spread "
          f"{(e.max() - e.min()) * 1e3:.2e} mEh", flush=True)
    if DEPTH["hit"]:
        ended, code = f"NOT PICTURED ({DEPTH['hit']})", "beyond the cap"
    else:
        which = c["level_tracked"]
        code = (f"level {which}" if which is not None else "no complete level")
        ended = (f"the term's level no. {which} of the converged window"
                 if which is not None else
                 "NO complete level of the term (a split or a mixed level: "
                 "disclosed, not refused)")
    below, above = c["level_below"], c["level_gap"]
    gaps = ("below " + ("none (the lowest)" if np.isnan(below)
                        else f"{below:.3f} mEh")
            + ", above " + ("none in the fresh solve" if np.isnan(above)
                            else f"{above:.3f} mEh"))
    print(f"      the tracking ended on {ended}; its gaps: {gaps}; window "
          f"closure {c['closure']:.1e}; core leak {c['core_leak']:.1e}; "
          f"orbitals {c['ortho']:.1e}; eigenpairs {c['residual']:.1e}",
          flush=True)
    for key, text in (("foreign_below", "the other-spin roots under the level"),
                      ("parity", "the tracked roots' parity"),
                      ("purity", "the tracked roots' max variances (L^2, S^2)"),
                      ("seed_parity", "the seed read the parity key")):
        if key in c:
            print(f"      {text}: {c[key]}", flush=True)
    cfg = state_populations(list(sol.states), s, rows)
    print(f"      the ensemble's electrons: {config_text(cfg)}", flush=True)
    if certified:
        certified_spectrum(_SUB, space, sol.states[0].mo_coeff, own,
                           "the converged window's own frozen spectrum",
                           first=16)
        own_meters = meter(_SUB.mol, sol.states[0].active, space.sector,
                           [st.ci for st in sol.states])
    else:
        _states, _meters, own_meters = spectrum(
            _SUB, space, sol.states[0].mo_coeff, own,
            "the converged window's own frozen spectrum", tracked=list(sol.states))
    print(f"      the tracked roots' own meters in it: {hist_text(own_meters)}",
          flush=True)
    e2 = None
    st0 = sol.states[0]
    try:
        t1 = time.time()
        e2 = price_pyscf(st0)
        empty = resorted(st0)
        extra = ""
        if empty:
            with partition_as_solved():
                e2_solved = price_pyscf(st0)
            extra = (f"; PySCF's partition, which re-sorts {empty} empty "
                     f"active orbital(s), reads {e2 * 1e3:+.3f}")
            e2 = e2_solved
        print(f"      root 0 priced ({time.time() - t1:.0f} s): static "
              f"{(st0.e_ref - E_ROHF) * 1e3:+.3f} | E(2) {e2 * 1e3:+.3f} | "
              f"total {(st0.e_ref - E_ROHF) * 1e3 + e2 * 1e3:+.3f} mEh, the "
              f"window as solved{extra}", flush=True)
    except Exception:                      # reported, never masked
        print(f"      [pricing failed]\n{traceback.format_exc()}", flush=True)
    return {"term": name, "level": level, "conv": sol.conv, "dE": d_e,
            "config": cfg, "ended": code, "e2": e2, "sol": sol,
            "active": np.array(st0.active)}


def start_m(sub) -> Built:
    """The (6,13)m window: the minimal family's base (the converged
    (4,12)m active block) beside the reference's closed s pair -- its
    pure-s sector -- on the purified 4-pair core; sector (5,1)."""
    mol, mf = sub.mol, sub.mf
    base = ladder.converged_base(sub)
    ncore = ladder.core_pairs(sub, SECTOR_6)
    core = purified_core_orbitals(mol, mf, ncore)[0]
    s = mf.get_ovlp()
    j, v = pair_mo(mol, mf, ncore)
    v = np.asarray(v, dtype=float)
    rows = shell_rows(mol)
    pure = np.zeros_like(v)
    pure[rows[0]] = v[rows[0]]
    kept = float(pure @ s @ pure)
    if not 0.9 < kept < 1.1:
        raise ValueError(f"the reference's s pair keeps {kept:.4f} of its "
                         f"S-norm in the s sector -- not a closed s pair")
    pure /= np.sqrt(kept)
    act = base.space.active
    pair = orthogonalize(pure[:, None], act, s)
    mo = build_full_mo(mf, occupied_core_idx(mf, ncore), np.hstack([act, pair]),
                      c_core=core)
    report = tuple(base.report) + (
        f"s channel: the reference's closed s pair (occupied column {j}, "
        f"occ {mf.mo_occ[j]:.1f}), its pure-s sector (the pair keeps "
        f"{kept:.6f} of its S-norm there); the base's {act.shape[1]} "
        f"columns beside it; {ncore} core pairs",)
    return Built(ActiveSpace(mo, ncore, act.shape[1] + 1, SECTOR_6), report)


# per start: (the name, how its window is built, the (term, seed level)
# pairs tracked there) -- the ground configuration's own basin first
STARTS = (
    ("(6,13)m [base + the 7s pair]", start_m,
     (("5L", 0), ("5L", 1), ("7M", 0))),
    ("(6,13)@r1", lambda sub: ladder.CASES["(6,13)@r1"].window(sub),
     (("5L", 0), ("5L", 1), ("7M", 0), ("7L", 0))),
    ("(6,13) as built", lambda sub: ladder.CASES["(6,13)"].window(sub),
     (("5L", 0),)),
)


def survey(sub) -> None:
    """The start windows built and certified before the long solves, the
    model chemistry, and the path section's machinery smoked on the
    frozen base window (two macro cycles each)."""
    mol = sub.mol
    s = sub.mf.get_ovlp()
    ecp = (mol.ecp if isinstance(mol.ecp, str)
           else mol.ecp[next(iter(mol.ecp))])
    channels = [ln.split()[1] for ln in ecp.splitlines()
                if len(ln.split()) == 2 and ln.split()[1] in "SPDFGHI"]
    print("===== the model chemistry =====", flush=True)
    print(f"  ECP: {' / '.join(ecp.splitlines()[:2])} -- the semi-local "
          f"channels {channels}; {mol.nelectron} electrons; AO rows per l: "
          f"{ {l: len(idx) for l, idx in shell_rows(mol).items()} }",
          flush=True)
    for wname, build, _plan in STARTS:
        print(f"\n===== the start {wname} =====", flush=True)
        t0 = time.time()
        built = build(sub)
        space = built.space
        for line in built.report:
            print(f"  {line}", flush=True)
        dev = space.certify(sub.mf)
        print(f"  built in {time.time() - t0:.0f} s: {space.ncore} core "
              f"pairs, {space.ncas} active columns, sector {space.sector} "
              f"({sector_dimension(space.ncas, *space.sector)} determinants); "
              f"orthonormality {dev:.1e}; closure meters "
              + ", ".join(f"{k} {v:.1e}"
                          for k, v in space.closure(mol).items())
              + "; the columns' (l, member): "
              + str(lm_labels(mol, s, space.active)), flush=True)
    print("\n===== the path section's machinery, smoked on the frozen "
          "(4,12)@r1 window (two macro cycles each; nothing here is a "
          "result) =====", flush=True)
    frozen = ladder.CASES["(4,12)@r1"].window(sub).space
    free_path(sub, frozen, 17, cycles=2)
    free_path(sub, frozen, None, cycles=2)


def base_terms(sub) -> list:
    """The base window (4 electrons, the 7s^2 pair in the frozen core):
    the two 5L configurations, each at its own constrained optimum."""
    print("\n===== the base window (4,12)m: the 5L term's levels =====",
          flush=True)
    space = ladder.CASES["(4,12)m"].window(sub).space
    states, meters, _ = spectrum(
        sub, space, space.mo, sector_dimension(space.ncas, *space.sector),
        "the base window's whole sector", keep={L5}, first=0)
    complete = [c for c in term_levels(states, meters, L5, ladder.NROOTS)
                if len(c) == ladder.NROOTS]
    print(f"  complete 5L levels: {len(complete)}", flush=True)
    out = []
    with capped():
        for level in range(min(2, len(complete))):
            rec = run_term(NAME5, L5, ladder.NROOTS, level, space,
                           budget=routes.BUDGET)
            if rec is not None:
                out.append(rec)
    return out


def side_by_side(rows) -> None:
    """``rows``: ``(start, record)`` per ensemble."""
    by = {}
    for wname, rec in rows:
        by.setdefault((rec["term"], rec["level"]), []).append((wname, rec))
    for (name, level), group in by.items():
        print(f"  {name}, seeded on level {level}:", flush=True)
        for wname, rec in group:
            e2 = f"{rec['e2'] * 1e3:+.3f}" if rec["e2"] is not None else "n/a"
            tot = (f"{rec['dE'] + rec['e2'] * 1e3:+.3f}"
                   if rec["e2"] is not None else "n/a")
            print(f"    {wname[:34]:34s} {rec['dE']:+9.3f} mEh | "
                  f"{rec['conv']:>13s} | ended on {rec['ended']:16s} | "
                  f"{config_text(rec['config'])} | E(2) root 0 {e2:>8s} | "
                  f"total {tot}", flush=True)


def terms_section(sub) -> None:
    survey(sub)
    base = base_terms(sub)
    records, starts = [], {}
    for wname, build, plan in STARTS:
        print(f"\n===== the start {wname}: the terms =====", flush=True)
        space = starts[wname] = build(sub).space
        width = min(SPECTRUM, sector_dimension(space.ncas, *space.sector))
        with capped(wide=(space, width)):
            states, meters, _ = spectrum(
                sub, space, space.mo, width,
                f"the frozen window's lowest {width} roots")
            for key, level in plan:
                name, term, nroots = TERMS[key]
                found = [c for c in term_levels(states, meters, term, nroots)
                         if len(c) == nroots]
                where = (f"the frozen window's level no. {level}, roots "
                         f"{found[level][0]}..{found[level][-1]}"
                         if len(found) > level else
                         f"not among the frozen window's lowest "
                         f"{len(states)} roots -- the seed deepens")
                print(f"\n  === {name}, seeded on level {level} ({where}) =====",
                      flush=True)
                rec = run_term(name, term, nroots, level, space)
                if rec is not None:
                    records.append((wname, rec))
    print("\n===== the six-electron ensembles side by side (mEh vs ROHF) =====",
          flush=True)
    side_by_side(records)
    print("\n===== the base window's ensembles (4 electrons: a different "
          "frozen core -- not comparable with the rows above) =====",
          flush=True)
    side_by_side([("(4,12)m", rec) for rec in base])
    print("\n===== the best per term among the six-electron runs (the lowest "
          "ensemble reached from any start) =====", flush=True)
    best = {}
    for _wname, rec in records:
        if rec["term"] not in best or rec["dE"] < best[rec["term"]]["dE"]:
            best[rec["term"]] = rec
    for name, rec in sorted(best.items(), key=lambda kv: kv[1]["dE"]):
        e2 = (f"{rec['e2'] * 1e3:+.3f}" if rec["e2"] is not None else "n/a")
        tot = (f"{rec['dE'] + rec['e2'] * 1e3:+.3f}"
               if rec["e2"] is not None else "n/a")
        print(f"    {name:20s} {rec['dE']:+9.3f} mEh | "
              f"{config_text(rec['config'])} | E(2) {e2:>8s} | total {tot}",
              flush=True)
    r1 = starts["(6,13)@r1"].active
    ground = base[0]["active"] if base else None
    print("\n===== the radials: each six-electron converged block against its "
          "start's,\n  the (6,13)@r1 window's and the base's ground block "
          "(mean principal cosine per l) =====", flush=True)
    for wname, rec in records:
        others = [("its start", starts[wname].active), ("@r1", r1)]
        if ground is not None:
            others.append(("the base ground", ground))
        print(f"    {rec['term'][:18]:18s} from {wname[:26]:26s} | "
              + " | ".join(f"vs {name}: {cosines(_SUB, rec['active'], cols)}"
                           for name, cols in others), flush=True)
    experiment()


def experiment() -> None:
    """NIST Handbook, U I (cm^-1): the levels and their (2J+1)-weighted
    centroids -- the spin-free energies to first order, the quantity a
    scalar-relativistic ECP computes."""
    e5 = np.array([0.0, 3800.829, 7645.645, 11308.153, 14845.326])
    w5 = 2 * np.arange(6, 11) + 1
    a = (8118.632 - 6249.029) / 7
    e7 = 6249.029 + np.cumsum([0.0] + [a * j for j in range(7, 13)])
    w7 = 2 * np.arange(6, 13) + 1
    c5, c7 = (e5 * w5).sum() / w5.sum(), (e7 * w7).sum() / w7.sum()
    print("\n===== experiment (NIST Handbook, U I; cm^-1) =====\n"
          f"  5f^3 6d 7s^2 5L: J = 6..10 at {e5.tolist()}; its (2J+1)-weighted\n"
          f"     centroid {c5:.1f} -- the spin-free energy to first order\n"
          "  5f^3 6d^2 7s 7M: J = 6 at 6249.029, J = 7 at 8118.632 (no further\n"
          f"     7M level is on record in this repo); by the Lande rule (A = "
          f"{a:.4f})\n"
          f"     J = 8..12 would lie at {np.round(e7[2:], 0).tolist()} and the "
          f"centroid at\n"
          f"     {c7:.1f} -- an extrapolation, not a measurement\n"
          f"  so 7M - 5L reads {(c7 - c5):.0f} cm^-1 = "
          f"{(c7 - c5) / CM * 1e3:.1f} mEh\n"
          f"  (1 mEh = {CM / 1e3:.1f} cm^-1 = {27.211386 / 1e3:.5f} eV)",
          flush=True)


# ------------------------------------------------------------- the free path

def free_path(sub, space, nroots, cycles=PATH_CYCLES) -> None:
    """PySCF-direct on a frozen window: the state average of the lowest
    ``nroots`` roots (None: the single root), metered at the end of
    every macro cycle (the single root: every fourth); then the
    converged window's composition and its own frozen spectrum."""
    mol, mf = sub.mol, sub.mf
    ncore, ncas, sector = space.ncore, space.ncas, space.sector
    s = mf.get_ovlp()
    rows = shell_rows(mol)
    every = 1 if nroots else 4
    label = (f"the state average of the lowest {nroots} roots" if nroots
             else "the single root")
    print(f"\n===== the free route on {space.ncas} active columns, sector "
          f"{sector}: {label} =====", flush=True)
    mc = mcscf.CASSCF(mf, ncas, sector)
    mc.conv_tol = 1e-7
    mc.max_cycle_macro = cycles
    end = {"flag": False, "imacro": 0}
    real_rotate = mc.rotate_mo

    def rotate(mo, u, log=None):
        end["flag"] = True          # the next callback is the macro cycle's end
        return real_rotate(mo, u, log)

    mc.rotate_mo = rotate

    def cb(envs):
        if not end["flag"]:
            return          # a micro-iteration callback: mo is stale vs fcivec
        end["flag"] = False
        m = int(envs["imacro"])
        end["imacro"] = m
        mo = np.asarray(envs["mo"], dtype=float)
        ci = envs["fcivec"]
        ci = ([np.asarray(c) for c in ci] if isinstance(ci, (list, tuple))
              else [np.asarray(ci)])
        e_mean = float(np.mean(np.asarray(envs["e_tot"], dtype=float)))
        dms = [fci.direct_spin1.make_rdm1(c, ncas, sector) for c in ci]
        pop = populations(mo[:, ncore:ncore + ncas], dms, s, rows)
        if (m - 1) % every:
            text = "not metered this cycle"
        else:
            # PySCF's state average hands the loop one averaged e_cas: the
            # roots' own CAS energies are evaluated in the cycle's orbitals
            # (the free routes' raw core fold)
            h1, eri = routes.cas_hamiltonian(mol, mf, mo[:, ncore:ncore + ncas],
                                             mo[:, :ncore], "raw")
            e_roots = np.array([
                fci.direct_spin1.energy(h1, eri, np.asarray(c), ncas, sector)
                for c in ci])
            end["roots"] = e_roots + (e_mean - float(e_roots.mean()))
            end["cycle"] = m
            met = meter(mol, mo[:, ncore:ncore + ncas], sector, ci)
            groups = {}
            for (l2, s2), d in zip(met, (end["roots"] - E_ROHF) * 1e3):
                groups.setdefault((round(l2, 1), round(s2, 1)), []).append(d)
            text = (f"{len(ci)} tracked roots: " + "; ".join(
                f"{len(v)} x (<L2> {a:g}, <S2> {b:g}) at {min(v):+.3f}..{max(v):+.3f}"
                for (a, b), v in sorted(groups.items(), key=lambda kv: min(kv[1]))))
        print(f"    macro cycle {m:3d} [{time.time() - t0:5.0f} s]: <e_tot> "
              f"{(e_mean - E_ROHF) * 1e3:+9.3f} mEh | the ensemble's "
              f"electrons {config_text(pop)} | {text}", flush=True)

    mc.callback = cb
    if nroots:
        mc.state_average_([1.0 / nroots] * nroots)
    t0 = time.time()
    mc.kernel(space.mo)
    print(f"  converged: {bool(mc.converged)}; {end['imacro']} macro cycles "
          f"({time.time() - t0:.0f} s)", flush=True)
    mo = np.asarray(mc.mo_coeff, dtype=float)
    if nroots:
        nsa = cistring.num_strings(ncas, sector[0])
        nsb = cistring.num_strings(ncas, sector[1])
        ci0 = [np.asarray(c).ravel().reshape(nsa, nsb) for c in mc.ci]
        cas = routes._readout(mf, space, mo, nroots, ci0)
    else:
        cas = routes._readout(mf, space, mo, 1)
    states = [routes.State(cas, k) for k in range(nroots or 1)]
    meters = meter(mol, mo[:, ncore:ncore + ncas], sector,
                   [st.ci for st in states])
    names, w = shell_weights(mol, mo[:, ncore:ncore + ncas], s)
    print("  the converged window's columns by dominant l (the weight): "
          + " ".join(f"{names[int(np.argmax(row))]}({np.max(row):.2f})"
                     for row in w), flush=True)
    readout = np.array([st.e_ref for st in states])
    if "roots" in end and end["cycle"] == end["imacro"]:
        print(f"  the last cycle's roots against the readout's (the same "
              f"span): max |dE| "
              f"{np.abs(np.sort(end['roots']) - readout).max() * 1e3:.2e} mEh",
              flush=True)
    print(f"  the readout's roots in that window ({len(states)}):", flush=True)
    head(states, meters, s, rows, set(), len(states))
    spectrum(sub, space, mo, OWN, "the converged window's own frozen spectrum",
             keep=KEEP, first=FREE_FIRST)


def path_section(sub) -> None:
    space = ladder.CASES["(6,13)@r1"].window(sub).space
    free_path(sub, space, 17)
    free_path(sub, space, None)


# ------------------------------------------------- the ground term's parent

PRICED = {**TERMS, "5K": ("5K (L = 7, S = 2)", (56.0, 6.0), 15)}


def restart(sub, base, rec) -> ActiveSpace:
    """A route restarted from a constrained solution: its ACTIVE block
    assembled on the start window's own core (``converged_base``'s
    idiom).  The optimizer returns its core block in another gauge --
    the span unchanged (``core_leak`` ~1e-16), the columns no longer
    sector-pure -- which the lm-pure basis refuses; the active block is
    orthogonal to the core span and carries the relaxation."""
    mo = build_full_mo(sub.mf, occupied_core_idx(sub.mf, base.ncore),
                       rec["active"], c_core=base.core)
    return ActiveSpace(mo, base.ncore, base.ncas, base.sector)


def price_levels(sub, space, mo, title, nroots=70) -> None:
    """Root 0 of every complete level of the declared terms in a
    converged window, priced in the window as solved: the terms'
    dynamic correlation compared inside ONE window."""
    states, meters, _ = spectrum(sub, space, mo, nroots, title, keep=set(),
                                 first=6)
    s, rows = sub.mf.get_ovlp(), shell_rows(sub.mol)
    print(f"  every complete declared level of {title}, priced (root 0, "
          f"mEh):", flush=True)
    for _key, (name, term, n) in PRICED.items():
        for j, c in enumerate(lev for lev in term_levels(states, meters, term, n)
                              if len(lev) == n):
            st = states[c[0]]
            e2 = price_pyscf(st)
            d = (st.e_ref - E_ROHF) * 1e3
            print(f"    {name:20s} level {j}: roots {c[0]:3d}..{c[-1]:3d} | "
                  f"static {d:+9.3f} | E(2) {e2 * 1e3:+9.3f} | total "
                  f"{d + e2 * 1e3:+9.3f} | "
                  f"{config_text(state_populations([states[k] for k in c], s, rows))}",
                  flush=True)


def ground_section(sub) -> None:
    """The ground term's parent, 5L of 5f^3 6d 7s^2, from the one window
    where it is the lowest level: the converged window of the 5f^2 6d^2
    7s^2 5L (:func:`run_term` from (6,13)@r1, level 0).  The chained
    start is the same constrained route seeded on that window's lowest
    5L level; it reports whether the parent keeps the window's ground
    or 7M takes the roots."""
    r1 = ladder.CASES["(6,13)@r1"].window(sub).space
    with capped(wide=(r1, SPECTRUM)):
        print("\n===== the 5f^2 6d^2 7s^2 5L's window, rebuilt =====", flush=True)
        a = run_term(NAME5, L5, 17, 0, r1)
    if a is None:
        return
    wa = restart(sub, r1, a)
    with capped():
        price_levels(sub, wa, wa.mo, "the 5f^2 6d^2 7s^2 5L's window")
        print("\n===== the ground term's parent from that window: the "
              "constrained route seeded on its lowest 5L level =====", flush=True)
        b = run_term(NAME5, L5, 17, 0, wa)
        if b is not None:
            wb = restart(sub, r1, b)
            price_levels(sub, wb, wb.mo, "the window the chained start "
                         "converged to")
    m = start_m(sub).space
    with capped(wide=(m, SPECTRUM)):
        c = run_term(TERMS["7M"][0], TERMS["7M"][1], 19, 0, m)
    if c is not None:
        with capped():
            price_levels(sub, restart(sub, m, c), restart(sub, m, c).mo,
                         "the 7M window")


# ------------------------------------------------- the certified cold spectra

PARENT = (72.0, 6.0, -1.0)      # 5L of 5f^3 6d 7s^2: (<L^2>, <S^2>, parity)
EVEN5 = (72.0, 6.0, 1.0)        # 5L of 5f^2 6d^2 7s^2 (the other configuration)
SEPTET = (90.0, 12.0, -1.0)     # 7M of 5f^3 6d^2 7s
QUINTET_K = (56.0, 6.0, -1.0)   # 5K of 5f^3 6d 7s^2
LETTERS = "SPDFGHIKLMNOQR"      # L = 0, 1, 2, ...
DECLARED = {                    # the terms a six-electron window's levels name
    "5L odd": ("5L of 5f^3 6d 7s^2", PARENT, 17),
    "5L even": ("5L of 5f^2 6d^2 7s^2", EVEN5, 17),
    "7M odd": ("7M of 5f^3 6d^2 7s", SEPTET, 19),
    "5K odd": ("5K of 5f^3 6d 7s^2", QUINTET_K, 15),
}


def term_symbol(l2, s2, parity) -> str:
    """The term a level's meters name: ``<L^2>`` -> L, ``<S^2>`` ->
    2S+1, the parity -> ``-`` (odd) or ``+`` (even); ``?`` where the
    expectations are no eigenvalues."""
    big_l = (np.sqrt(1.0 + 4.0 * l2) - 1.0) / 2.0
    spin = (np.sqrt(1.0 + 4.0 * s2) - 1.0) / 2.0
    if (abs(big_l - round(big_l)) > 1e-3 or abs(spin - round(spin)) > 1e-3
            or round(big_l) >= len(LETTERS)):
        return "?"
    return (f"{2 * int(round(spin)) + 1}{LETTERS[int(round(big_l))]}"
            + ("-" if parity < 0 else "+"))


def _configs(norb, na, nb, ls) -> list:
    """Each determinant's electrons-per-l configuration (a sorted tuple
    of (l, n)), in the determinant order the meters read."""
    out = []
    for det in determinant_basis(norb, na, nb):
        n = {}
        for j in det:
            l = ls[j % norb]
            n[l] = n.get(l, 0) + 1
        out.append(tuple(sorted(n.items())))
    return out


def _leading(ci, ncas, sector, configs) -> str:
    """The configuration sector carrying the most weight of one root,
    and that weight."""
    w = ci_in_detbasis_order(np.asarray(ci).ravel(), ncas, *sector)
    weight = {}
    for x, cfg in zip(np.real(w) ** 2, configs):
        weight[cfg] = weight.get(cfg, 0.0) + x
    cfg, top = max(weight.items(), key=lambda kv: kv[1])
    return " ".join(f"{'spdfgh'[l]}{n}" for l, n in cfg) + f" {top:.3f}"


def certified_spectrum(sub, space, mo, nroots, title, first=FIRST) -> tuple:
    """One fresh exact solve of the sector in the window whose [core |
    active] is ``mo``'s -- no warm start, no penalty -- with EVERY
    meter per root: (<L^2>, <S^2>, parity, var L^2, var S^2).  The
    levels (neighbours within ``CLUSTER``) are printed with their
    term symbol; the first ``first`` of them.  Returns ``(states,
    reads)``."""
    mol, mf = sub.mol, sub.mf
    dim = sector_dimension(space.ncas, *space.sector)
    nroots = min(nroots, dim)
    t0 = time.time()
    s = mf.get_ovlp()
    mo = orthonormalize(mo, s, space.ncore, space.ncas)
    win = ActiveSpace(mo, space.ncore, space.ncas, space.sector)
    cas = routes._readout(mf, win, mo, nroots, exact=True)
    states = [routes.State(cas, k) for k in range(nroots)]
    ls = routes._column_ls(mol, s, win.active)
    m = Meters(mol, win.active, win.sector, ls=ls)
    reads = [m.of(st.ci) + (m.parity(st.ci),) + m.purity(st.ci)
             for st in states]
    configs = _configs(space.ncas, *space.sector, ls)
    leading = [_leading(st.ci, space.ncas, space.sector, configs)
               for st in states]
    print(f"  {title} ({len(states)} roots of {dim} determinants, "
          f"{time.time() - t0:.0f} s):", flush=True)
    rows = shell_rows(mol)
    groups = []
    for k, st in enumerate(states):
        if groups and (st.e_ref - states[groups[-1][-1]].e_ref) * 1e3 <= CLUSTER:
            groups[-1].append(k)
        else:
            groups.append([k])
    for j, g in enumerate(groups[:first]):
        e = np.array([states[k].e_ref for k in g])
        r0 = reads[g[0]]
        same = all(max(abs(a - b) for a, b in zip(reads[k][:3], r0[:3]))
                   <= 1e-3 for k in g)
        l2 = [reads[k][0] for k in g]
        s2 = [reads[k][1] for k in g]
        par = [reads[k][2] for k in g]
        name = term_symbol(*r0[:3]) if same else "mixed"
        print(f"    level {j:4d}, roots {g[0]:4d}..{g[-1]:4d} ({len(g):2d}) "
              f"{name:>7s}: {(e.mean() - E_ROHF) * 1e3:+9.3f} mEh  spread "
              f"{(e.max() - e.min()) * 1e3:.4f} | <L2> {min(l2):8.4f}"
              f"..{max(l2):8.4f} var {max(reads[k][3] for k in g):.1e} | "
              f"<S2> {min(s2):.1f}..{max(s2):.1f} var "
              f"{max(reads[k][4] for k in g):.1e} | parity {min(par):+.4f}"
              f"..{max(par):+.4f} | "
              f"{config_text(state_populations([states[k] for k in g], s, rows))}"
              f" | leading {leading[g[0]]}", flush=True)
    if len(groups) > first:
        print(f"    ({len(groups) - first} further level(s) not printed)",
              flush=True)
    return states, reads


def spectrum_section(sub) -> None:
    """The four start windows frozen, each its whole-sector cold
    spectrum with every meter."""
    print("\n===== the start windows, frozen: the independent cold "
          "spectra =====", flush=True)
    base = ladder.CASES["(4,12)m"].window(sub).space
    certified_spectrum(
        sub, base, base.mo, sector_dimension(base.ncas, *base.sector),
        "the base (4,12)m [5f, 6d; the 7s^2 pair in the frozen core]",
        first=30)
    for wname, build, _plan in STARTS:
        space = build(sub).space
        certified_spectrum(sub, space, space.mo, SPECTRUM,
                           f"the start {wname}", first=FIRST)


# ------------------------------------------------------------- the held parent

NAME_P = "5L of 5f^3 6d 7s^2 (L = 8, S = 2, odd)"


def price_certified(sub, space, mo, title) -> None:
    """Root 0 of every complete declared level in a converged window,
    priced in PySCF's partition and with the window as solved."""
    states, reads = certified_spectrum(sub, space, mo, OWN, title, first=16)
    s, rows = sub.mf.get_ovlp(), shell_rows(sub.mol)
    print(f"  every complete declared level of {title}, priced (root 0, "
          f"mEh):", flush=True)
    for key, (name, term, n) in DECLARED.items():
        for j, c in enumerate(lev for lev in term_levels(states, reads, term, n)
                              if len(lev) == n):
            st = states[c[0]]
            d = (st.e_ref - E_ROHF) * 1e3
            default = price_pyscf(st)
            with partition_as_solved():
                solved = price_pyscf(st)
            print(f"    {key:8s} level {j}: roots {c[0]:3d}..{c[-1]:3d} | "
                  f"static {d:+9.3f} | E(2) PySCF {default * 1e3:+9.3f} | "
                  f"as solved {solved * 1e3:+9.3f} (resorted "
                  f"{resorted(st)}) | total {d + solved * 1e3:+9.3f} | "
                  f"{config_text(state_populations([states[k] for k in c], s, rows))}",
                  flush=True)


def held_section(sub) -> None:
    """The ground term's parent held by its spin (the module
    docstring)."""
    print("\n===== the parent held by its spin: 5L of 5f^3 6d 7s^2, "
          "keyed (72, 6, -1), 17 roots =====", flush=True)
    base = ladder.CASES["(4,12)m"].window(sub).space
    m = start_m(sub).space
    r1 = ladder.CASES["(6,13)@r1"].window(sub).space
    records = []
    print("\n  --- the base (4,12)m: nothing to hold (sector (4,0) holds "
          "S = 2 only); the table's row must come back ---", flush=True)
    with capped():
        rec = run_term(NAME_P, PARENT, 17, 0, base, own=OWN, spin=2,
                       certified=True)
    if rec is not None:
        records.append(("the base (4,12)m", rec))
    print("\n  --- the windows: 7M's own and the even 5L's, rebuilt by "
          "their constrained runs ---", flush=True)
    with capped(wide=(r1, SPECTRUM)):
        even = run_term(NAME5, L5, 17, 0, r1)
    with capped(wide=(m, SPECTRUM)):
        septet = run_term(TERMS["7M"][0], TERMS["7M"][1], 19, 0, m)
    windows = [("(6,13)m [base + the 7s pair]", m)]
    if septet is not None:
        windows.append(("7M's own window", restart(sub, m, septet)))
    if even is not None:
        windows.append(("the even 5L's window", restart(sub, r1, even)))
    print("\n  --- the parent, held, from each window ---", flush=True)
    with capped():
        for wname, space in windows:
            rec = run_term(f"the parent from {wname}", PARENT, 17, 0, space,
                           own=OWN, spin=2, certified=True)
            if rec is not None:
                records.append((wname, rec))
        rec = run_term("the parent from (6,13)m, REPEATED", PARENT, 17, 0, m,
                       own=OWN, spin=2, certified=True)
        if rec is not None:
            records.append(("(6,13)m, repeated", rec))
    print("\n===== the held parent side by side (mEh vs ROHF) =====",
          flush=True)
    for wname, rec in records:
        sol, c = rec["sol"], rec["sol"].certificate
        print(f"    {wname[:34]:34s} {rec['dE']:+9.3f} | {rec['conv']:>13s} "
              f"| spread {(max(s.e_ref for s in sol.states) - min(s.e_ref for s in sol.states)) * 1e3:.2e} "
              f"| closure {c['closure']:.1e} | {config_text(rec['config'])} "
              f"| E(2) root 0 {rec['e2'] * 1e3:+8.3f} | total "
              f"{rec['dE'] + rec['e2'] * 1e3:+9.3f}", flush=True)
    own = [rec for wname, rec in records if wname.startswith("(6,13)m [")]
    if own:
        window = restart(sub, m, own[0])
        with capped():
            price_certified(sub, window, window.mo, "the parent's own window")


def main(argv=None) -> int:
    global _SUB, E_ROHF
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--sections", nargs="+", default=["terms", "path"],
                   choices=["survey", "terms", "path", "ground", "spectrum",
                            "held"])
    args = p.parse_args(argv)
    _SUB = Substrate.load()
    E_ROHF = rohf_energy()
    phases()
    for section in args.sections:
        {"survey": survey, "terms": terms_section, "path": path_section,
         "ground": ground_section, "spectrum": spectrum_section,
         "held": held_section}[section](_SUB)
    return 0


if __name__ == "__main__":
    sys.exit(main())
