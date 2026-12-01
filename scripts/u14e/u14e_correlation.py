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
records whose (reference hash, basis/ECP hashes, Hamiltonian, route,
tie, partition policy, code digest) do not match, or of which either is
not converged or not CERTIFIED -- the term key besides where the
comparison is a same-term one; :func:`comparison_compatible` refuses
the rest.  (The solver's literal settings are the code digest's.)

THE GATE (:func:`require_certified_term`).  A route run with
``strict=False`` returns what it tracked and only DISCLOSES a split,
mixed or foreign-tracked level; the read does not.  Before a state is
dumped or recorded every clause of :func:`refusals` must hold: the
declared count of components; each root's <L^2>, <S^2> and (a
three-key term) parity within the library's identity band; the
variances, the level's E_CAS spread, the closure meter and the
eigenvector residual under their bands; and the fresh solve's verdict
that the tracked roots are ONE complete level of the term.  The
identity and variance readings are taken here, on the roots that will
be dumped.  :func:`validate_store` re-reads the same clauses from the
records before anything is written.

THE STORE.  ``scripts/u14e/term_correlation.json`` is the CANONICAL
store: only the full named campaign writes it; a run over a subset of
the states must name ``--output-prefix`` (:func:`output_paths`).  A
schema-2 record names every energy by its readout convention (root 0
/ term mean; :func:`readouts`).  The archived schema-1 store still
renders: its ``e_cas_meh`` is root 0, its ``total_term_meh`` is root-0
E_CAS plus the term-mean E2, and the tables say so.

THE PROVENANCE.  The input fingerprint (the input hashes, the PySCF
version, the tie) says what a run was fed; the run digest adds the
code digest -- the sources the run executes -- and the settings.  A
revision alone does not identify code: a working tree may run a script
its revision does not contain.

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
provenance name, never the trusted rung's) -- only once certified.

Run from the repo root -- one detached process:
    OMP_NUM_THREADS=32 python scripts/u14e/u14e_correlation.py --tie \\
        | tee logs/u14e_correlation.log          # the canonical store
    python scripts/u14e/u14e_correlation.py --tie --states 5Lo@6-13 \\
        --output-prefix <prefix>                  # a probe: <prefix>.json/.md/.csv
    python scripts/u14e/u14e_correlation.py --render   # the tables from the store, no calculation
    python scripts/u14e/u14e_correlation.py --certify  # the dumped wavefunctions, re-metered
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
from pyscf import fci, lib, mcscf  # noqa: E402

from atomterm.operators import window_closure  # noqa: E402
from atomterm.windows import l_per_row  # noqa: E402

from vv import cases as ladder  # noqa: E402
from vv.meters import Meters  # noqa: E402
from vv.pricing import (ensemble_occupations, partition_as_solved,  # noqa: E402
                        price_classes, price_pyscf, resorted)
from vv.reference import Substrate, rohf_energy  # noqa: E402
from vv.routes import (BUDGET, LEVEL_TOL, SEED_DEV, State, _cold,  # noqa: E402
                       _column_ls, radial_sa, residual_norm, term_levels)
from vv.windows import ActiveSpace  # noqa: E402

HOME = Path(__file__).resolve().parents[2]
OUT = HOME / "scripts" / "u14e"
RUNGS = HOME / "elements" / "U14e" / "rungs"
CANONICAL = "term_correlation"      # the canonical store's stem; its tables
TABLES = "TERM_CORRELATION"         # carry the upper-case stem
CODED = ("scripts/u14e/u14e_correlation.py", "scripts/u14e/vv",
         "src/atomterm")            # the sources a run executes
SCHEMA = 2
HASHED = ("elements/U14e/rungs/rohf.chk", "data/u_dyall_cut_basis.txt",
          "data/u_stuttgart_rlc_ecp78.txt")
POLICY = "as_solved"
CLASSES = ("Sr", "Si", "Sijrs", "Sijr", "Srsi", "Srs", "Sij", "Sir")
NO_INACTIVE_HOLE = ("Sr", "Srs")     # the perturbers without an inactive hole
FROZEN_ROOTS = 130                   # the cold solve's depth in an optimized window
EH_EV = 27.211386245988

# the gate's bands beside the library's own (SEED_DEV: a root's
# distance to the term's key; LEVEL_TOL, mEh: a level's spread)
GATE_EIGVEC = 1e-4     # ||(H - E) Psi||, Eh: a readout's vector precision
                       # (re-metered on the archived states 2.5e-06..1.9e-05)
GATE_CLOSURE = 1e-10   # the converged window's closure meter (observed
                       # 3.8e-13 on m-tied windows; the per-(l, m) mask
                       # leaves 1e-05..4e-04)
GATE_PURITY = 1e-4     # var L^2, var S^2 of a tracked root (re-metered on
                       # the archived states: var L^2 <= 1.1e-05, var S^2
                       # <= 2.9e-05 -- both largest on an unheld term)
CLASS_TOL = 1e-4       # mEh: a class sum against its kernel (observed 4e-08)

# what a partition-sensitive E(2) comparison must share (the solver's
# literal settings are the code digest's: they are source)
PROVENANCE = ("reference_hash", "basis_hash", "ecp_hash", "hamiltonian",
              "route", "tie", "partition_policy", "code_digest")
# (the quantity, the readout convention): a record's energies are
# ``<quantity>_<readout>_meh``
READOUTS = tuple((q, c) for q in ("e_cas", "e2", "total")
                 for c in ("root0", "term_mean"))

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

E_ROHF = HASHES = FINGERPRINT = DIGEST = CODE = None
TIE = False


def _sha(rel) -> str:
    return hashlib.sha256((HOME / rel).read_bytes()).hexdigest()


def code_digest() -> str:
    """sha256 over the sources a run executes (:data:`CODED`: this
    script, the ``vv`` package, ``atomterm``) -- a working tree is
    identified even when its revision does not contain the script."""
    h = hashlib.sha256()
    for rel in CODED:
        path = HOME / rel
        for f in sorted(path.glob("*.py")) if path.is_dir() else [path]:
            h.update(f.relative_to(HOME).as_posix().encode() + b"\0"
                     + f.read_bytes() + b"\0")
    return h.hexdigest()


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


# ------------------------------------------------------------------- the gate

def refusals(rec: dict) -> list[str]:
    """Why a record may not be published or compared -- the term gate's
    clauses, read from the record (empty: it may).

    An optimized state shows its certificates (the route's readings
    and the gate's meters); a frozen level shows its component count.
    A record of neither kind, or one without its readings, is refused.

    Notes
    -----
    The identity band and the level's spread band are the library's
    own; the variances, the closure meter and the eigenvector
    residual have theirs here (:data:`GATE_PURITY`, ...).  The
    archived schema-1 records carry no ``level_tracked`` and no
    per-root readings: the gate refuses them, as it should.
    """
    bad = []
    if str(rec["conv"]).endswith("*"):
        bad.append(f"not converged ({rec['conv']})")
    n = TERMS[rec["term"]][2]
    if rec.get("frozen"):
        if rec.get("components") != n:
            bad.append(f"a frozen level of {rec.get('components')} "
                       f"components; the term has {n}")
        return bad
    c = rec.get("certificates") or {}
    if not c:
        return bad + ["no certificates: the state did not pass the term gate"]
    if c.get("components") != n:
        bad.append(f"{c.get('components')} components; the term has {n}")
    if c.get("level_tracked") is None:
        bad.append("the tracked roots are not one complete level of the "
                   "term in the fresh solve of the converged window")
    key = TERMS[rec["term"]][1]
    clauses = [("L^2", c.get("l2"), key[0]), ("S^2", c.get("s2"), key[1])]
    if len(key) == 3:
        clauses.append(("parity", c.get("parity"), key[2]))
    for name, reading, want in clauses:
        if reading is None:
            bad.append(f"no {name} reading")
        elif max(abs(want - x) for x in reading) > SEED_DEV:
            bad.append(f"{name} reads {reading}, the term's key {want:g}")
    for name, value, band in (
            ("var L^2", (c.get("purity") or (None,))[0], GATE_PURITY),
            ("var S^2", (c.get("purity") or (None, None))[1], GATE_PURITY),
            ("closure", c.get("closure"), GATE_CLOSURE),
            ("eigvec residual", c.get("eigvec"), GATE_EIGVEC),
            ("spread, mEh", c.get("spread_meh"), LEVEL_TOL)):
        if value is None:
            bad.append(f"no {name} reading")
        elif not value <= band:
            bad.append(f"{name} {value:.2e}, above {band:g}")
    return bad


def term_readings(states, certificate: dict, three: bool) -> dict:
    """The term gate's own meters on the tracked roots: the route's
    certificate completed by each root's <L^2>, <S^2> and (a three-key
    term) the parity, their variances, the level's E_CAS spread and
    the component count.

    Parameters
    ----------
    states : the roots as they are dumped -- one orbital set.
    certificate : the route's readings (``closure``, ``eigvec``,
        ``level_tracked``, the gaps).
    three : the term's key carries a parity.

    Returns
    -------
    The record's ``certificates`` dict (``parity`` where ``three``).
    """
    st0 = states[0]
    m = Meters(st0.mol, st0.active, st0.nelecas,
               ls=_column_ls(st0.mol, st0.mf.get_ovlp(), st0.active)
               if three else None)
    of = [m.of(st.ci) for st in states]
    var = [m.purity(st.ci) for st in states]
    c = dict(certificate)
    c["components"] = len(states)
    c["l2"] = (min(x[0] for x in of), max(x[0] for x in of))
    c["s2"] = (min(x[1] for x in of), max(x[1] for x in of))
    if three:
        par = [m.parity(st.ci) for st in states]
        c["parity"] = (min(par), max(par))
    c["purity"] = (max(x[0] for x in var), max(x[1] for x in var))
    c["spread_meh"] = float(np.ptp([st.e_ref for st in states]) * 1e3)
    return c


def require_certified_term(sol, term, n) -> dict:
    """THE TERM GATE on a solved state, before it is dumped or
    recorded: the route's certificate completed by the gate's own
    meters on the tracked roots (:func:`term_readings`), and every
    clause of :func:`refusals` holding.

    Parameters
    ----------
    sol : the route's solution (``vv.routes.Solution``).
    term : the term's key -- (L(L+1), S(S+1)) or with the parity.
    n : the term's components in the sector.

    Returns
    -------
    The record's ``certificates`` dict.

    Raises
    ------
    ValueError : no declared term carries the key, or a clause fails
        (the message names each reading) -- the state is neither
        dumped nor recorded.
    """
    declared = [k for k, (name, key, count) in TERMS.items()
                if tuple(key) == tuple(term) and count == n]
    if not declared:
        raise ValueError(f"no declared term reads {tuple(term)} with "
                         f"{n} components")
    c = term_readings(sol.states, sol.certificate, len(term) == 3)
    bad = refusals({"term": declared[0], "conv": sol.conv,
                    "certificates": c})
    if bad:
        raise ValueError(f"{declared[0]}: the state is not certified as "
                         "the declared term -- " + "; ".join(bad))
    return c


# ------------------------------------------------------------------- the runs

def dump(tag, sol) -> None:
    """The solved state under its own provenance name (never the trusted
    rung's)."""
    path = RUNGS / f"review_{tag.replace('@', '_')}.chk"
    st = sol.states[0]
    RUNGS.mkdir(parents=True, exist_ok=True)
    lib.chkfile.save(str(path), "review/mo", np.asarray(st.mo_coeff))
    lib.chkfile.save(str(path), "review/ci",
                     np.asarray([s.ci for s in sol.states]))
    lib.chkfile.save(str(path), "review/e_cas",
                     np.asarray([s.e_cas for s in sol.states]))
    lib.chkfile.save(str(path), "review/ncas",
                     np.asarray([st.ncore, st.ncas, *st.nelecas]))


def load_review(tag, sub) -> list:
    """The states a run dumped under its tag (:func:`dump`), rebuilt on
    the substrate: each root's CI vector on the orbitals it was solved
    in, with its CAS energy and the partition -- ready for the meters
    (no solver runs, nothing is priced).

    Parameters
    ----------
    tag : the state's tag, as :func:`solve` wrote it.
    sub : the reference substrate (``vv.reference.Substrate``).

    Returns
    -------
    The roots as ``vv.routes.State`` objects.
    """
    path = RUNGS / f"review_{tag.replace('@', '_')}.chk"
    e = np.atleast_1d(np.asarray(lib.chkfile.load(str(path), "review/e_cas")))
    ncore, ncas, na, nb = (int(x) for x in
                           lib.chkfile.load(str(path), "review/ncas"))
    mc = mcscf.CASCI(sub.mf, ncas, (na, nb))
    mc.mo_coeff = lib.chkfile.load(str(path), "review/mo")
    mc.ncore = ncore
    mc.ci = lib.chkfile.load(str(path), "review/ci")
    mc.e_cas = e
    mc.e_tot = e[0]
    mc.canonicalization = False
    return [State(mc, k) for k in range(len(e))]


def certify(tags) -> int:
    """Re-meter the states dumped under ``tags`` with the gate's own
    instruments -- the wavefunctions AS STORED: every reading of
    :func:`term_readings`, the closure meter and the eigenvector
    residual taken again, each beside the store's own reading.  The
    one clause NOT re-read is the fresh solve's verdict on the level
    (it needs the solve); it is reported as stored or as not stored,
    never assumed.  No solver runs, nothing is priced, nothing is
    written.

    Returns
    -------
    0 when every clause the stored wavefunctions can show holds on
    every tag, else 1.
    """
    sub = Substrate.load()
    path = OUT / f"{CANONICAL}.json"
    stored = {r["state"]: r for r in
              json.loads(path.read_text())["records"]} if path.exists() else {}
    refused = 0
    for tag in tags:
        states = load_review(tag, sub)
        old = stored.get(tag, {}).get("certificates") or {}
        c = term_readings(states, {
            "level_tracked": old.get("level_tracked"),
            "closure": max(window_closure(sub.mol, states[0].active).values()),
            "eigvec": residual_norm(states)},
            three=len(TERMS[STATES[tag][2]][1]) == 3)
        # the level's verdict is the fresh solve's to give
        bad = [e for e in refusals({"state": tag, "term": STATES[tag][2],
                                    "conv": "re-metered", "certificates": c})
               if "not one complete level" not in e]
        refused += bool(bad)
        verdict = (f"level tracked {c['level_tracked']}" if c["level_tracked"] is not None
                   else "level verdict not stored (the run predates the gate)")
        print(f"===== {tag}: {c['components']} components, re-metered from "
              f"review_{tag.replace('@', '_')}.chk | {verdict}\n"
              f"  L^2 {c['l2']}, S^2 {c['s2']}, parity {c['parity']}\n"
              f"  var L^2 {c['purity'][0]:.1e}, var S^2 {c['purity'][1]:.1e}, "
              f"spread {c['spread_meh']:.2e} mEh | closure {c['closure']:.1e}, "
              f"eigvec residual {c['eigvec']:.1e}\n"
              f"  as stored: parity {old.get('parity')}, purity {old.get('purity')}, "
              f"closure {old.get('closure')}, eigvec {old.get('eigvec')}"
              + ("" if not bad else
                 "\n  NOT CERTIFIED: " + "; ".join(bad)), flush=True)
    print(f"\n  {len(tags) - refused} of {len(tags)} states clean on every clause "
          "the stored wavefunctions can show", flush=True)
    return 1 if refused else 0


def solve(sub, tag, tie) -> dict:
    """One state at its own constrained optimum, certified by the term
    gate before it is dumped (:func:`require_certified_term`)."""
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
          f"{c.get('eigvec', float('nan')):.1e}, level tracked "
          f"{c.get('level_tracked')}, foreign below "
          f"{c.get('foreign_below')}", flush=True)
    c = require_certified_term(sol, term, n)
    dump(tag, sol)
    return {"tag": tag, "term": term_key, "window": window, "sol": sol,
            "states": list(sol.states), "certificates": c, "conv": sol.conv,
            "frozen": False, "components": n,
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
                        "term": key, "frozen": True, "components": len(c),
                        "window": run["window"], "states": [states[c[0]]],
                        "certificates": None, "conv": "frozen",
                        "route": run["route"] + ", frozen"})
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
    """One record: a state (at its own optimum, or frozen in a window)
    -- the run's identity and every energy by its readout convention
    (:data:`READOUTS`; a frozen level has no term mean)."""
    states = run["states"]
    full = run["certificates"] is not None    # a term at its own optimum
    st0 = states[0]
    priced = price(states if full else [st0], classes=True)
    # the term's components: all of an optimized state, the level's
    # count where a frozen level is priced by its root 0
    e2 = np.array(priced["e2"]) * 1e3
    e_cas = (np.array([st.e_ref for st in states]) - E_ROHF) * 1e3
    c = run["certificates"] or {}
    rec = {
        "input_fingerprint": FINGERPRINT,
        "run_digest": DIGEST,
        "code_digest": CODE,
        "pyscf": version("pyscf"),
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
        "frozen": run["frozen"],
        "components": run["components"],
        "spin_held": c.get("spin"),
        "tie": TIE,
        "conv": run["conv"],
        "partition_policy": POLICY,
        "resorted": resorted(st0),
        "e_cas_eh": st0.e_ref,
        "e_cas_roots_meh": e_cas.tolist(),
        "e2_roots_meh": e2.tolist(),
        "e_cas_root0_meh": float(e_cas[0]),
        "e_cas_term_mean_meh": float(np.mean(e_cas)) if full else None,
        "e_cas_term_spread_meh": float(np.ptp(e_cas)) if full else None,
        "e2_root0_meh": float(e2[0]),
        "e2_term_mean_meh": float(e2.mean()) if full else None,
        "e2_term_spread_meh": float(np.ptp(e2)) if full else None,
        "total_root0_meh": float(e_cas[0] + e2[0]),
        "total_term_mean_meh": float(np.mean(e_cas + e2)) if full else None,
        "classes_meh": {k: v["energy"] * 1e3
                        for k, v in priced["classes"].items()},
        "class_norms": {k: v["norm"] for k, v in priced["classes"].items()},
        "electrons_per_l": electrons_per_l(st0.mol, st0.active, [_rdm(st0)],
                                           st0.mf.get_ovlp()),
        "natural_occupations": (ensemble_occupations(states).tolist()
                                if full else None),
        # a frozen level carries no certificates of its own (the window's
        # certified state does)
        "certificates": ({k: c.get(k) for k in (
            "ortho", "residual", "eigvec", "core_leak", "closure",
            "anisotropy", "parity", "purity", "foreign_below", "spin",
            "level_tracked", "level_gap", "level_below", "components",
            "l2", "s2", "spread_meh")} if full else None),
    }
    rec["class_sum_meh"] = priced["class_sum"] * 1e3
    rec["class_sum_dev_meh"] = rec["class_sum_meh"] - rec["e2_root0_meh"]
    groups = {}
    for k, v in rec["classes_meh"].items():
        g = "no_inactive_hole" if k in NO_INACTIVE_HOLE else "with_inactive_hole"
        groups[g] = groups.get(g, 0.0) + v
    rec["perturber_groups_meh"] = groups
    g = rec["perturber_groups_meh"]
    print(f"  [{run['tag']}] E_CAS {rec['e_cas_root0_meh']:+9.3f} | "
          f"E2 root 0 {rec['e2_root0_meh']:+9.3f} | "
          + (f"term mean {rec['e2_term_mean_meh']:+9.3f} (spread "
             f"{rec['e2_term_spread_meh']:.3f}) | " if full else "")
          + f"total root 0 {rec['total_root0_meh']:+9.3f}"
          + (f", term mean {rec['total_term_mean_meh']:+9.3f}" if full else "")
          + f" mEh | resorted {rec['resorted']} | class sum - kernel "
          f"{rec['class_sum_dev_meh']:+.1e} mEh | inactive hole "
          f"{g['with_inactive_hole']:+.3f} / none "
          f"{g['no_inactive_hole']:+.3f} ({priced['seconds']:.0f} s)",
          flush=True)
    return rec


def readouts(rec: dict) -> dict:
    """A record's energies in mEh by its readout convention,
    ``{<quantity>_<readout>_meh: value | None}`` (:data:`READOUTS`).

    A schema-2 record is read as stored.  The archived schema-1
    record carries root-0 E_CAS as ``e_cas_meh`` and no per-root
    E_CAS: its term-mean E_CAS and total are None (not stored), and
    its ``total_term_meh`` -- root-0 E_CAS plus the term-mean E2 --
    is returned as ``total_legacy_meh`` (None in a schema-2 record),
    never as a term-mean total.
    """
    out = {f"{q}_{c}_meh": rec.get(f"{q}_{c}_meh") for q, c in READOUTS}
    out["total_legacy_meh"] = None
    if "e_cas_meh" in rec:
        out["e_cas_root0_meh"] = rec["e_cas_meh"]
        out["total_legacy_meh"] = rec.get("total_term_meh")
    return out


def readout_deltas(a: dict, b: dict) -> dict:
    """``b - a`` of E_CAS, E2 and total under each readout convention
    (each from matching per-root quantities; None where a record does
    not carry the quantity)."""
    x, y = readouts(a), readouts(b)
    return {c: {q: None if x[f"{q}_{c}_meh"] is None
                    or y[f"{q}_{c}_meh"] is None
                    else y[f"{q}_{c}_meh"] - x[f"{q}_{c}_meh"]
                for q in ("e_cas", "e2", "total")}
            for c in ("root0", "term_mean")}


def comparison_compatible(a: dict, b: dict) -> None:
    """Refuse a delta between two records that do not share the
    provenance a partition-sensitive E(2) depends on
    (:data:`PROVENANCE`), or of which either is not converged, not a
    certified optimized state, or not a complete frozen level."""
    for key in PROVENANCE:
        if a.get(key) != b.get(key):
            raise ValueError(
                f"records {a['state']!r} and {b['state']!r} differ in "
                f"{key}: {a.get(key)!r} vs {b.get(key)!r} -- no delta "
                f"between them")
    for r in (a, b):
        bad = refusals(r)
        if bad:
            raise ValueError(f"record {r['state']!r} is not certified: "
                             + "; ".join(bad))


def deltas(records, a_tag, b_tag, same_term) -> dict:
    """``b - a`` between two CERTIFIED optimized states that are
    comparable (and of one term where ``same_term``): E_CAS, E2 and
    total under each readout convention (:func:`readout_deltas`),
    both term keys and the orbital convention named.

    Raises
    ------
    ValueError : the records are not comparable; a frozen level is
        named (it is compared where it lies, in its window's table);
        or ``same_term`` is claimed for two different terms.
    """
    a, b = (next(r for r in records if r["state"] == tag) for tag in (a_tag, b_tag))
    if a.get("frozen") or b.get("frozen"):
        raise ValueError(f"{a_tag} or {b_tag} is a frozen level: it is "
                         "compared where it lies, in its window's table")
    comparison_compatible(a, b)
    if same_term and a["term_key"] != b["term_key"]:
        raise ValueError(f"{a_tag} and {b_tag} are not the same term")
    return {"from": a_tag, "to": b_tag, "same_term": same_term,
            "term_keys": [a["term_key"], b["term_key"]],
            "orbitals": "own optima", **readout_deltas(a, b)}


# ------------------------------------------------------------------ renders

def _sci(v, fmt=".1e"):
    return "—" if v is None else format(v, fmt)


def comparison_rows(d: dict, records) -> list[tuple]:
    """The rows a comparison is shown as -- ``(readout, dE_CAS, dE2,
    dtotal)``, mEh, ``to`` minus ``from``.

    A schema-2 comparison carries both conventions.  The archived
    schema-1 comparison was formed as E_CAS root 0, E2 term mean and
    total = root-0 E_CAS + term-mean E2: it is shown as stored, so
    labelled, beside its root-0 row recomputed from the records' own
    stored quantities (nothing in the store changes).
    """
    if "root0" in d:
        return [(c, *(d[c][q] for q in ("e_cas", "e2", "total")))
                for c in ("root0", "term_mean")]
    legacy = ("legacy", d["d_e_cas_meh"], d["d_e2_meh"], d["d_total_meh"])
    found = [next((r for r in records if r["state"] == tag), None)
             for tag in (d["from"], d["to"])]
    if None in found:
        return [legacy]
    r0 = readout_deltas(*found)["root0"]
    return [("root0", r0["e_cas"], r0["e2"], r0["total"]), legacy]


LEGACY_LABEL = "legacy †"     # the archived convention: see the page's header


def _total(ro: dict) -> str:
    """A record's term-mean total; the archived one, marked, where the
    record predates the per-root totals."""
    if ro["total_term_mean_meh"] is not None:
        return _both(ro["total_term_mean_meh"])
    if ro["total_legacy_meh"] is not None:
        return _both(ro["total_legacy_meh"]) + " †"
    return "—"


def tables(meta, records, comps) -> tuple[str, list[list]]:
    """The two renders of a store: the Markdown page and the CSV rows
    (its header first).  Every readout convention is named where it is
    used: root 0 against root 0, or the term mean against the term
    mean -- inside one fixed window always the former."""
    # a state at its own optimum carries the term means; a frozen level
    # does not
    own = [r for r in records if r["e2_term_mean_meh"] is not None]
    parent = next((r for r in own if r["state"] == SHOWN_WINDOW), None)
    # the levels around the parent in its own window; the parent itself
    # (its own window's first level) is not repeated
    frozen = [r for r in records if r["e2_term_mean_meh"] is None
              and r["solved_in"] == SHOWN_WINDOW
              and (parent is None
                   or r["state"] != f"{SHOWN_WINDOW}/{parent['term']}")]
    other_windows = sorted({r["solved_in"] for r in records
                            if r["e2_term_mean_meh"] is None
                            and r["solved_in"] != SHOWN_WINDOW})
    legacy = any("e_cas_meh" in r for r in records)
    certified = meta.get("schema") == SCHEMA
    run_id = meta.get("run_digest") or meta.get("run_hash", "")
    run_label = ("run digest" if certified
                 else "input fingerprint, stored as `run_hash`")
    lines = ["# U14e -- the term-resolved correlation read", "",
             f"Generated {meta['when']} by `scripts/u14e/u14e_correlation.py` "
             f"(pyscf {meta['pyscf']}; m-tied windows, tie = {meta['tie']}; "
             f"{run_label} `{run_id[:16]}`).  mEh against the ROHF rung "
             "/ eV.  `E_CAS` is a certified state's energy (root 0); `E2` the "
             "strongly contracted NEVPT2 correction with the window as solved "
             "(root 0, and the term mean over the components with its spread); "
             "neither is a static or a dynamic correlation energy.  The "
             "readouts are kept apart: a total is quoted per convention -- "
             "root 0 against root 0, or the term mean of the per-root totals."
             + ("  † the archived convention: root-0 E_CAS plus the term-mean "
                "E2 -- these records predate the per-root totals."
                if legacy else "")
             + "  Every class sum "
             f"reproduces the kernel within {max(abs(r['class_sum_dev_meh']) for r in records):.0e} mEh; "
             "PySCF's prelude would re-partition nothing on these states "
             f"(resorted {max(r['resorted'] for r in records)} everywhere).  "
             "The records: `term_correlation.json`.", ""]
    shells = sorted({str(k) for r in own for k in r["electrons_per_l"]}, key=int)
    lines += ["**The states at their own optima**", "",
              "| state | term | E_CAS | E2 (spread) | total, root 0 | total, "
              f"term mean | {' / '.join('spdfghiklmno'[int(k)] for k in shells)} "
              "electrons | closure | purity (var L², S²) "
              "| parity | residual | level | other-spin roots below |",
              "|---|---|---:|---|---:|---:|---|---:|---|---|---:|---:|---|"]
    for r in own:
        c = r["certificates"]
        ro = readouts(r)
        # the electrons per l: string keys from the store, ints in memory
        e = {str(k): v for k, v in r["electrons_per_l"].items()}
        fb = c.get("foreign_below")
        lines.append(
            f"| `{r['state']}` | {TERMS[r['term']][0]} | {_both(ro['e_cas_root0_meh'])} "
            f"| {_both(ro['e2_term_mean_meh'])} ({r['e2_term_spread_meh']:.3f}) "
            f"| {_both(ro['total_root0_meh'])} | {_total(ro)} | "
            f"{' / '.join(f'{e[k]:.2f}' for k in shells)} | "
            f"{_sci(c.get('closure'))} | "
            f"{_sci((c.get('purity') or (None,))[0])}, "
            f"{_sci((c.get('purity') or (None, None))[1])} | "
            f"{_sci((c.get('parity') or (None,))[0], '+.4f')} | "
            f"{_sci(c.get('eigvec'))} | "
            f"{'—' if c.get('level_tracked') is None else c['level_tracked']} | "
            f"{'—' if fb is None else f'{fb[0]}, ' + ('—' if fb[1] != fb[1] else _both(fb[1], '{:.3f} / {:+.4f}'))} |")
    lines += ["", "**The matched comparisons (`to` minus `from`; each readout "
              "convention its own row)**", "",
              "| from | to | same term | readout | ΔE_CAS | ΔE2 | Δtotal |",
              "|---|---|---|---|---:|---:|---:|"]
    for d in comps:
        for readout, cas, e2, total in comparison_rows(d, records):
            lines.append(
                f"| `{d['from']}` | `{d['to']}` | "
                f"{'yes' if d['same_term'] else 'no (a term gap)'} | "
                f"{LEGACY_LABEL if readout == 'legacy' else readout} | "
                f"{_both(cas)} | {_both(e2)} | {_both(total)} |")
    lines += ["", ("Every comparison passed `comparison_compatible` (one "
                   "reference, basis, ECP, Hamiltonian, route, tie, partition "
                   "policy, code digest and solver settings; both converged "
                   "and certified)."
                   if certified else
                   "The archived comparisons passed the guard as it was (one "
                   "reference, basis, ECP, route and tie; both converged); "
                   "their records predate the term gate."), ""]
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
    if frozen and parent is not None:
        po = readouts(parent)
        lines += ["", f"**The levels of `{SHOWN_WINDOW}` (the parent's own "
                      "window), root 0 frozen where it lies against the "
                      "parent's root 0**", "",
                  "| level | E_CAS | E2 | total |", "|---|---:|---:|---:|"]
        for r in frozen:
            ro = readouts(r)
            lines.append(
                f"| `{r['state']}` | {_both(ro['e_cas_root0_meh'] - po['e_cas_root0_meh'])} "
                f"| {_both(ro['e2_root0_meh'] - po['e2_root0_meh'])} | "
                f"{_both(ro['total_root0_meh'] - po['total_root0_meh'])} |")
        gaps = []
        for w in [SHOWN_WINDOW] + other_windows:
            pair = {r["term"]: r for r in records
                    if r["e2_term_mean_meh"] is None and r["solved_in"] == w
                    and r["state"] == f"{w}/{r['term']}"}
            if parent["term"] in pair and "7Mo" in pair:
                gaps.append(f"`{w}` {_both(pair['7Mo']['total_root0_meh'] - pair[parent['term']]['total_root0_meh'], '{:+.2f} / {:+.3f}')}")
        if gaps:
            lines += ["", "7M° minus 5L° in the root-0 totals, both frozen "
                      "in one window: " + "; ".join(gaps) + "."]
    lines.append("")
    ev = lambda x: None if x is None else x * EH_EV / 1e3
    header = (["state", "term", "solved_in", "frozen", "components"]
              + [f"{q}_{c}_meh" for q, c in READOUTS]
              + ["e_cas_term_spread_meh", "e2_term_spread_meh",
                 "total_legacy_meh", "e_cas_root0_ev", "e2_root0_ev",
                 "total_root0_ev", "total_term_mean_ev", "resorted",
                 "class_sum_dev_meh"] + list(CLASSES))
    rows = [header]
    for r in records:
        ro = readouts(r)
        rows.append(
            [r["state"], r["term"], r["solved_in"],
             r.get("frozen", r["e2_term_mean_meh"] is None),
             r.get("components")]
            + [ro[f"{q}_{c}_meh"] for q, c in READOUTS]
            + [r.get("e_cas_term_spread_meh"), r["e2_term_spread_meh"],
               ro["total_legacy_meh"], ev(ro["e_cas_root0_meh"]),
               ev(ro["e2_root0_meh"]), ev(ro["total_root0_meh"]),
               ev(ro["total_term_mean_meh"]), r["resorted"],
               r["class_sum_dev_meh"]] + [r["classes_meh"][k] for k in CLASSES])
    return "\n".join(lines), rows


def write_tables(table: Path, csvt: Path, text: str, rows: list[list]) -> None:
    """The page and the CSV rows to their two files."""
    table.write_text(text)
    with csvt.open("w", newline="") as fh:
        csv.writer(fh).writerows(rows)


# --------------------------------------------------------------------- main

def _commit() -> str:
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=HOME,
                              capture_output=True, text=True, check=True
                              ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def output_paths(states, prefix=None) -> tuple[Path, Path, Path]:
    """Where a run writes its store and its two tables -- the CANONICAL
    files (``term_correlation.json``, ``TERM_CORRELATION.md`` /
    ``.csv``) for the full named campaign; ``<prefix>.json`` / ``.md``
    / ``.csv`` under ``prefix``.  A subset of the states never writes
    the canonical store: a probe must name its prefix.

    Parameters
    ----------
    states : the tags a run solves.
    prefix : the output stem (default None: the canonical files).

    Returns
    -------
    ``(store, table, csv)``.

    Raises
    ------
    ValueError : a subset of the declared states without a prefix, or
        a subset whose prefix is the canonical stem.
    """
    full = sorted(states) == sorted(STATES)
    canonical = OUT / CANONICAL
    if prefix is None:
        if not full:
            raise ValueError(
                f"a run over {list(states)} is not the full campaign "
                f"{list(STATES)}: it does not write the canonical store "
                f"-- name --output-prefix <stem>")
        return (canonical.with_suffix(".json"), OUT / f"{TABLES}.md",
                OUT / f"{TABLES}.csv")
    stem = Path(prefix)
    if not full and stem.resolve() == canonical.resolve():
        raise ValueError(
            "a subset of the states does not write the canonical "
            "store: choose another --output-prefix")
    return (Path(f"{stem}.json"), Path(f"{stem}.md"), Path(f"{stem}.csv"))


def run_settings(states, tie) -> dict:
    """What a run was asked to do -- the manifest's settings half."""
    return {"states": list(states), "policy": POLICY, "tie": bool(tie),
            "frozen_roots": FROZEN_ROOTS, "budget": BUDGET}


def fingerprints(hashes: dict, tie: bool, states, code: str) -> tuple[str, str]:
    """``(the input fingerprint, the run digest)`` of a run.

    The input fingerprint is the archived ``run_hash``: the input
    hashes in :data:`HASHED` order, the PySCF version and the tie.  The
    run digest is taken over the manifest -- the fingerprint, the code
    digest, the settings and the library versions -- so two runs of
    one input under different code or settings never share it.

    Parameters
    ----------
    hashes : ``{hashed path: sha256}``.
    tie : the m-tied parameterization.
    states : the tags the run solves.
    code : the code digest (:func:`code_digest`).
    """
    fed = hashlib.sha256(
        "".join(hashes[k] for k in HASHED).encode()
        + f"|{version('pyscf')}|{bool(tie)}".encode()).hexdigest()
    manifest = {"input_fingerprint": fed, "code_digest": code,
                "settings": run_settings(states, tie),
                "pyscf": version("pyscf"), "numpy": version("numpy"),
                "python": platform.python_version()}
    return fed, hashlib.sha256(
        json.dumps(manifest, sort_keys=True).encode()).hexdigest()


def validate_store(meta: dict, records: list, comps: list) -> None:
    """Refuse a store before anything is written: an uncertified or
    incomplete record, a provenance other than the run's, a partition
    policy other than the declared one (or more than one), a class sum
    off its kernel, a frozen level whose window's state is not in the
    store.

    Raises
    ------
    ValueError : the message lists every clause that failed.
    """
    errors = []
    if meta.get("schema") != SCHEMA:
        errors.append(f"schema {meta.get('schema')!r}, not {SCHEMA}")
    policy = (meta.get("settings") or {}).get("policy")
    if policy != POLICY:
        errors.append(f"the declared policy {policy!r} is not {POLICY!r}")
    if len({r["state"] for r in records}) != len(records):
        errors.append("duplicate state key")
    own = {r["state"] for r in records if not r.get("frozen")}
    for r in records:
        errors += [f"{r['state']}: {e}" for e in refusals(r)]
        for key, rel in zip(("reference_hash", "basis_hash", "ecp_hash"), HASHED):
            if r.get(key) != meta.get("hashes", {}).get(rel):
                errors.append(f"{r['state']}: {key} is not the run's")
        for key in ("code_digest", "run_digest", "input_fingerprint"):
            if r.get(key) != meta.get(key):
                errors.append(f"{r['state']}: {key} is not the run's")
        if r.get("partition_policy") != policy:
            errors.append(f"{r['state']}: partition policy "
                          f"{r.get('partition_policy')!r}, not {policy!r}")
        if not abs(r["class_sum_dev_meh"]) <= CLASS_TOL:
            errors.append(f"{r['state']}: the class sum misses the kernel "
                          f"by {r['class_sum_dev_meh']:.1e} mEh")
        if r.get("frozen") and r["solved_in"] not in own:
            errors.append(f"{r['state']}: frozen in {r['solved_in']!r}, "
                          f"which the store does not certify")
    known = {r["state"] for r in records}
    errors += [f"comparison {d.get('from')!r} -> {d.get('to')!r} names a "
               f"record outside the store"
               for d in comps if not {d.get("from"), d.get("to")} <= known]
    if errors:
        raise ValueError("refused before publication:\n  "
                         + "\n  ".join(errors))


def publish(paths, meta: dict, records: list, comps: list) -> None:
    """The ONE writer: a validated store and its two tables.

    Raises
    ------
    ValueError : :func:`validate_store` refuses (nothing is written).
    """
    validate_store(meta, records, comps)
    text, rows = tables(meta, records, comps)
    store, table, csvt = paths
    store.parent.mkdir(parents=True, exist_ok=True)
    store.write_text(json.dumps({"meta": meta, "records": records,
                                 "comparisons": comps}, indent=1) + "\n")
    write_tables(table, csvt, text, rows)


def main(argv=None) -> int:
    global E_ROHF, HASHES, FINGERPRINT, DIGEST, CODE, TIE
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--tie", action="store_true",
                   help="the m-tied radial parameterization (one rotation "
                        "per l) instead of the per-(l, m) mask")
    p.add_argument("--states", nargs="+", default=list(STATES),
                   choices=list(STATES),
                   help="the states to solve (default: all)")
    p.add_argument("--output-prefix", type=Path, default=None,
                   help="write <prefix>.json/.md/.csv instead of the "
                        "canonical files (required for a subset)")
    p.add_argument("--render", action="store_true",
                   help="re-render the tables from the store; no calculation")
    p.add_argument("--certify", action="store_true",
                   help="re-meter the states dumped under --states with the "
                        "gate's instruments; no calculation, nothing written")
    a = p.parse_args(argv)
    if a.certify:
        return certify(a.states)
    TIE = bool(a.tie)
    paths = output_paths(a.states, a.output_prefix)   # before anything runs
    store_path, table, csvt = paths
    if a.render:
        store = json.loads(store_path.read_text())
        TIE = store["meta"]["tie"]
        if store["meta"].get("schema") == SCHEMA:     # a certified store
            validate_store(store["meta"], store["records"],
                           store["comparisons"])
        write_tables(table, csvt, *tables(store["meta"], store["records"],
                                          store["comparisons"]))
        print(f"  rendered {table.name}, {csvt.name} from {store_path}",
              flush=True)
        return 0
    t_all = time.time()
    sub = Substrate.load()
    E_ROHF = rohf_energy()
    HASHES = {rel: _sha(rel) for rel in HASHED}
    CODE = code_digest()
    FINGERPRINT, DIGEST = fingerprints(HASHES, TIE, a.states, CODE)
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
        for readout, cas, e2, total in comparison_rows(d, records):
            print(f"  {d['from']:12s} -> {d['to']:12s} [{readout}] dE_CAS "
                  f"{_both(cas)} | dE2 {_both(e2)} | "
                  f"d_total {_both(total)}", flush=True)
    meta = {"schema": SCHEMA,
            "when": time.strftime("%Y-%m-%dT%H:%M:%S"),
            "pyscf": version("pyscf"), "numpy": version("numpy"),
            "python": platform.python_version(), "commit": _commit(),
            "command": " ".join(sys.argv), "tie": TIE,
            "settings": run_settings(a.states, TIE), "hashes": HASHES,
            "input_fingerprint": FINGERPRINT, "run_digest": DIGEST,
            "code_digest": CODE, "e_rohf": E_ROHF,
            "seconds": time.time() - t_all}
    publish(paths, meta, records, comps)
    print(f"\n  store {store_path}, table {table}, csv {csvt}; "
          f"{time.time() - t_all:.0f} s in all", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
