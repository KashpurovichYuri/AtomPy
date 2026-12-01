"""The term-resolved correlation read: ONE machine-readable record per
state (and per level frozen in a window), every record CERTIFIED
before it is dumped or published, the tables rendered from the records.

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

THE WINDOWS.  m-tied throughout: one radial rotation per l
(``radial_sa(tie=True)``).  The read is DEFINED on rotation-closed
windows; the per-(l, m) mask leaves a closure defect that the gate's
band refuses (map F15), so the parameterization is not a switch.

THE RULE (the user's, 2026-11-30): no delta is printed between two
records whose provenance differs -- reference hash, basis/ECP hashes,
Hamiltonian, route, partition policy, PySCF version, code digest
(:data:`PROVENANCE`) -- or of which either is not a complete,
certified term; the term key besides where the comparison is a
same-term one.  :func:`comparison_compatible` refuses the rest.  (The
solver's literal settings are the code digest's: they are source.)

THE GATE (:func:`require_certified_term`).  A route run with
``strict=False`` returns what it tracked and only DISCLOSES a split,
mixed or foreign-tracked level; the read does not.  Before a state is
dumped or recorded every clause must hold: the declared count of
components; each root's <L^2>, <S^2> and (a three-key term) parity
within the library's identity band; the variances, the level's E_CAS
spread, the closure meter and the eigenvector residual under their
bands; and the fresh solve's verdict that the tracked roots are ONE
complete level of the term.  The identity and variance readings are
taken here, on the roots that will be dumped (:func:`term_readings`).
A refusal is recorded beside the run's output and the campaign stops
(:class:`TermRefused`, :func:`write_refusal`): nothing partial is
published.  :func:`validate_store` re-reads the clauses from the
records before anything is written.

THE STORE.  ``scripts/u14e/term_correlation.json`` is the CANONICAL
store, written by the full named campaign alone.  A run over a subset
of the states -- any probe, the certified rerun -- names
``--output-prefix`` and writes ONLY files that are new or untracked
(:func:`output_paths`); its dumps go beside its prefix
(:func:`review_path`), so a probe never overwrites the canonical
wavefunctions.  The archived store (schema 1) predates the gate: it
is not rendered (its tables are the archived render) and the gate
refuses its records, as it should be; it is READ by
:func:`reproduction`, the instrument of the certified rerun.
A schema-2 record names every energy by its readout convention --
root 0, or the term mean of the per-root totals -- with the per-root
arrays beside; the comparisons are a view of the records, never
stored.

THE PROVENANCE (:class:`Identity`).  The input fingerprint (the input
hashes, the PySCF version) says what a run was fed; the run digest
adds the code digest -- the sources the run executes -- and the
settings.  A revision alone does not identify code: a working tree may
run a script its revision does not contain.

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

Run from the repo root -- one detached process:
    OMP_NUM_THREADS=32 python scripts/u14e/u14e_correlation.py \\
        | tee logs/u14e_correlation.log          # the canonical store
    OMP_NUM_THREADS=32 python scripts/u14e/u14e_correlation.py \\
        --output-prefix <stem>                    # a probe; the certified rerun
    python scripts/u14e/u14e_correlation.py --compare --output-prefix <stem>
                                                  # does <stem>.json reproduce the archived store?
    python scripts/u14e/u14e_correlation.py --render [--output-prefix <stem>]
    python scripts/u14e/u14e_correlation.py --certify [--output-prefix <stem>]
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
from dataclasses import dataclass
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
HASHED = ("elements/U14e/rungs/rohf.chk", "data/u_dyall_cut_basis.txt",
          "data/u_stuttgart_rlc_ecp78.txt")
CODED = ("scripts/u14e/u14e_correlation.py", "scripts/u14e/vv",
         "src/atomterm")            # the sources a run executes
POLICY = "as_solved"
SCHEMA = 2
HAMILTONIAN = "spin-free, scalar-relativistic ECP (78 core electrons)"
ROUTE = "radial@pur"                # the hold is a solver, not a route
CLASSES = ("Sr", "Si", "Sijrs", "Sijr", "Srsi", "Srs", "Sij", "Sir")
NO_INACTIVE_HOLE = ("Sr", "Srs")     # the perturbers without an inactive hole
FROZEN_ROOTS = 130                   # the cold solve's depth in an optimized window
EH_EV = 27.211386245988

# the gate's bands beside the library's own (SEED_DEV: a root's
# distance to the term's key; LEVEL_TOL, mEh: a level's spread)
GATE_EIGVEC = 1e-4     # ||(H - E) Psi||, Eh: a readout's vector precision
                       # (re-metered on the archived states 2.5e-06..1.9e-05)
GATE_CLOSURE = 1e-10   # the converged window's closure meter (re-metered
                       # 3.8e-13; the per-(l, m) mask leaves 1e-05..4e-04)
GATE_PURITY = 1e-4     # var L^2, var S^2 of a tracked root (re-metered on
                       # the archived states: var L^2 <= 1.1e-05, var S^2
                       # <= 2.9e-05 -- both largest on an unheld term)
CLASS_TOL = 1e-4       # mEh: a class sum against its kernel (observed 4e-08)

# what a partition-sensitive E(2) comparison must share
PROVENANCE = ("reference_hash", "basis_hash", "ecp_hash", "hamiltonian",
              "route", "partition_policy", "pyscf", "code_digest")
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
# the states at their own optima: tag -> (the window's builder, the
# term, the held spin or None)
STATES = {
    "5Lo@4-12m": (lambda sub: ladder.CASES["(4,12)m"].window(sub).space,
                  "5Lo", 2),
    "5Lo@6-13": (lambda sub: ladder.window_6_13_m(sub).space, "5Lo", 2),
    "7Mo@6-13": (lambda sub: ladder.window_6_13_m(sub).space, "7Mo", None),
    "5Le@6-13": (lambda sub: ladder.CASES["(6,13)@r1"].window(sub).space,
                  "5Le", None),
}
# (from, to, a same-term comparison?)
COMPARISONS = (("5Lo@4-12m", "5Lo@6-13", True),
               ("7Mo@6-13", "5Lo@6-13", False),
               ("5Lo@6-13", "5Le@6-13", False))
SHOWN_WINDOW = "5Lo@6-13"           # the window whose frozen levels the page shows

# the certified rerun's bands (mEh): E_CAS to 1e-07 Eh -- the basin's
# reproducibility (map F15: ensembles equal to 1.4e-08 Eh); E(2) and
# the totals to the instrument's floor (map F15, F16: 0.1 mEh between
# near-identical windows); the electrons per l to four digits
REPRODUCTION_TOL = {"e_cas_root0_meh": 1e-4, "e2_root0_meh": 0.1,
                    "e2_term_mean_meh": 0.1, "total_root0_meh": 0.1,
                    "electrons_per_l": 1e-4}


# ------------------------------------------------------------- the provenance

def _sha(rel) -> str:
    """sha256 of a file under the repo root."""
    return hashlib.sha256((HOME / rel).read_bytes()).hexdigest()


def code_digest() -> str:
    """sha256 over the sources a run executes (:data:`CODED`: this
    script, the ``vv`` package, ``atomterm``) -- a working tree is
    identified even when its revision does not contain the script.

    Returns
    -------
    The hex digest.
    """
    h = hashlib.sha256()
    for rel in CODED:
        path = HOME / rel
        for f in sorted(path.glob("*.py")) if path.is_dir() else [path]:
            h.update(f.relative_to(HOME).as_posix().encode() + b"\0"
                     + f.read_bytes() + b"\0")
    return h.hexdigest()


def run_settings(states) -> dict:
    """What a run was asked to do -- the manifest's settings half.

    Parameters
    ----------
    states : the tags a run solves.
    """
    return {"states": list(states), "policy": POLICY,
            "frozen_roots": FROZEN_ROOTS, "budget": BUDGET}


def fingerprints(hashes: dict, states, code: str) -> tuple[str, str]:
    """``(the input fingerprint, the run digest)`` of a run.

    The input fingerprint is the archived ``run_hash``: the input
    hashes in :data:`HASHED` order, the PySCF version and the tie flag
    (always true: THE WINDOWS).  The run digest is taken over the
    manifest -- the fingerprint, the code digest, the settings and the
    library versions -- so two runs of one input under different code
    or settings never share it.

    Parameters
    ----------
    hashes : ``{hashed path: sha256}``.
    states : the tags the run solves.
    code : the code digest (:func:`code_digest`).

    Returns
    -------
    ``(input_fingerprint, run_digest)``.
    """
    fed = hashlib.sha256(
        "".join(hashes[k] for k in HASHED).encode()
        + f"|{version('pyscf')}|True".encode()).hexdigest()
    manifest = {"input_fingerprint": fed, "code_digest": code,
                "settings": run_settings(states),
                "pyscf": version("pyscf"), "numpy": version("numpy"),
                "python": platform.python_version()}
    return fed, hashlib.sha256(
        json.dumps(manifest, sort_keys=True).encode()).hexdigest()


@dataclass(frozen=True)
class Identity:
    """A run's identity -- what every record of the run carries.

    Attributes
    ----------
    e_rohf : the reference energy, Eh -- the zero of every energy here.
    hashes : ``{hashed path: sha256}`` of :data:`HASHED` -- the rung,
        the basis, the ECP.
    input_fingerprint, run_digest : :func:`fingerprints`.
    code_digest : :func:`code_digest`.
    """

    e_rohf: float
    hashes: dict
    input_fingerprint: str
    run_digest: str
    code_digest: str


# --------------------------------------------------------------- the targets

def _tracked(path: Path) -> bool:
    """Whether git tracks ``path`` (a file outside any repository is
    not tracked)."""
    return subprocess.run(["git", "ls-files", "--error-unmatch", str(path)],
                          cwd=HOME, capture_output=True).returncode == 0


def output_paths(states, prefix=None) -> tuple[Path, Path, Path]:
    """Where a run writes its store and its two tables.

    Without ``prefix``: the CANONICAL files (:data:`CANONICAL`,
    :data:`TABLES`), and only for the full named campaign.  With
    ``prefix``: ``<prefix>.json`` / ``.md`` / ``.csv`` -- files that
    must be new or untracked, so no probe overwrites a committed store
    or table (``vv.json``, the canonical tables, ...).

    Parameters
    ----------
    states : the tags a run solves.
    prefix : the output stem (default None: the canonical files).

    Returns
    -------
    ``(store, table, csv)``.

    Raises
    ------
    ValueError : the canonical files are asked for a subset of the
        states; or a prefixed target exists and is tracked.
    """
    canonical = OUT / CANONICAL
    if prefix is None:
        if sorted(states) != sorted(STATES):
            raise ValueError(
                f"a run over {list(states)} is not the full campaign "
                f"{list(STATES)}: it does not write the canonical store "
                f"-- name --output-prefix <stem>")
        return (canonical.with_suffix(".json"), OUT / f"{TABLES}.md",
                OUT / f"{TABLES}.csv")
    paths = tuple(Path(f"{prefix}.{e}") for e in ("json", "md", "csv"))
    taken = [p for p in paths if _tracked(p)]
    if taken:
        raise ValueError(
            "a prefixed run writes only files that are new or untracked; "
            f"{taken[0]} is committed -- choose another --output-prefix")
    return paths


def review_path(tag, prefix=None) -> Path:
    """Where a run dumps a state and re-reads it: the canonical run
    under the rungs as ``review_<tag>.chk``; a prefixed run beside its
    prefix as ``<prefix>_<tag>.chk`` -- a probe never touches the
    canonical wavefunctions.

    Parameters
    ----------
    tag : the state's tag (``@`` becomes ``_``).
    prefix : the run's output stem (default None: the canonical run).

    Returns
    -------
    The chkfile's path.
    """
    safe = tag.replace("@", "_").replace("/", "_")
    return (RUNGS / f"review_{safe}.chk" if prefix is None
            else Path(f"{prefix}_{safe}.chk"))


# ------------------------------------------------------------------- the gate

class TermRefused(ValueError):
    """The term gate's refusal: the clauses that failed, with the
    readings they were read from.

    Attributes
    ----------
    refusals : the failed clauses, one string each.
    certificates : the readings.
    """

    def __init__(self, term: str, refusals: list, certificates: dict):
        super().__init__(f"{term}: the state is not certified as the "
                         "declared term -- " + "; ".join(refusals))
        self.refusals = list(refusals)
        self.certificates = dict(certificates)


def convergence_refusal(conv) -> list[str]:
    """The optimizer's convergence cell read: a cycle-capped run (the
    cell ends in ``*``), or a missing cell, is refused.

    Parameters
    ----------
    conv : the convergence cell.

    Returns
    -------
    The failed clause, or none.
    """
    return [] if conv and not str(conv).endswith("*") else [
        f"not converged ({conv})"]


def identity_refusals(term, n: int, c: dict) -> list[str]:
    """The term-identity clauses, read from readings ``c``: the
    component count; <L^2>, <S^2> and (a three-key term) the parity,
    each as (min, max) over the roots, within the library's identity
    band of the key; the level's E_CAS spread under the library's.

    Parameters
    ----------
    term : the term's key -- (L(L+1), S(S+1)) or with the parity.
    n : the term's declared components.
    c : ``components``, ``l2``, ``s2``, ``parity``, ``spread_meh``.

    Returns
    -------
    The failed clauses (empty: the readings carry the term).
    """
    key = tuple(term)
    bad = []
    if c.get("components") != n:
        bad.append(f"{c.get('components')} components; the term has {n}")
    clauses = [("L^2", c.get("l2"), key[0]), ("S^2", c.get("s2"), key[1])]
    if len(key) == 3:
        clauses.append(("parity", c.get("parity"), key[2]))
    for name, reading, want in clauses:
        if reading is None:
            bad.append(f"no {name} reading")
        elif max(abs(want - x) for x in reading) > SEED_DEV:
            bad.append(f"{name} reads {reading}, the term's key {want:g}")
    if not c.get("spread_meh", float("nan")) <= LEVEL_TOL:
        bad.append(f"spread {c.get('spread_meh')}, above {LEVEL_TOL:g} mEh")
    return bad


def state_refusals(c: dict, fresh: bool) -> list[str]:
    """An optimized state's clauses beyond its identity, read from the
    route's and the gate's readings ``c``: the fresh solve's verdict on
    the level; the variances; the closure meter; the eigenvector
    residual.

    Parameters
    ----------
    c : ``level`` (the index of the complete level carrying the tracked
        roots in the converged window; None when they are not one),
        ``purity`` (var L^2, var S^2), ``closure``, ``eigvec``.
    fresh : whether ``level`` is the fresh solve's own verdict (False:
        stored wavefunctions are re-metered -- the verdict is the
        solve's to give, and is not read).

    Returns
    -------
    The failed clauses (empty: the readings certify the state).
    """
    bad = []
    if fresh and c.get("level") is None:
        bad.append("the tracked roots are not one complete level of the "
                   "term in the fresh solve of the converged window")
    for name, value, band in (
            ("var L^2", (c.get("purity") or (None,))[0], GATE_PURITY),
            ("var S^2", (c.get("purity") or (None, None))[1], GATE_PURITY),
            ("closure", c.get("closure"), GATE_CLOSURE),
            ("eigvec residual", c.get("eigvec"), GATE_EIGVEC)):
        if value is None:
            bad.append(f"no {name} reading")
        elif not value <= band:
            bad.append(f"{name} {value:.2e}, above {band:g}")
    return bad


def refusals(rec: dict) -> list[str]:
    """Why a record may not be published or compared -- the term gate's
    clauses, read from the record (empty: it may).

    An optimized state shows its convergence and its certificates; a
    frozen level, the identity readings of its level.  A record
    without readings is refused.  The archived schema-1 records
    predate the gate and are refused, as they should be.

    Parameters
    ----------
    rec : a schema-2 record.

    Returns
    -------
    The failed clauses.
    """
    c = rec.get("certificates") or {}
    if not c:
        return ["no certificates: the state did not pass the term gate"]
    bad = []
    if not rec["frozen"]:
        bad = (convergence_refusal(rec.get("conv"))
               + state_refusals(c, fresh=True))
    return bad + identity_refusals(TERMS[rec["term"]][1],
                                   TERMS[rec["term"]][2], c)


def _ranges(of: list, three: bool) -> dict:
    """``(min, max)`` of each metered quantity over roots.

    Parameters
    ----------
    of : per root ``(<L^2>, <S^2>)`` or ``(…, parity)``.
    three : the term carries a parity key.

    Returns
    -------
    ``{"l2": …, "s2": …, "parity": …}`` (the parity under ``three``).
    """
    out = {"l2": (min(x[0] for x in of), max(x[0] for x in of)),
           "s2": (min(x[1] for x in of), max(x[1] for x in of))}
    if three:
        out["parity"] = (min(x[2] for x in of), max(x[2] for x in of))
    return out


def term_readings(states, certificate: dict, three: bool) -> dict:
    """The gate's own meters on the tracked roots: ``certificate``
    completed by each root's <L^2>, <S^2> and (a three-key term)
    parity, their variances, the level's E_CAS spread and the
    component count.

    Parameters
    ----------
    states : the roots as they are dumped -- one orbital set.
    certificate : the route's readings (``level``, ``closure``,
        ``eigvec``, the gaps).
    three : the term carries a parity key.

    Returns
    -------
    The record's ``certificates`` dict.
    """
    st0 = states[0]
    m = Meters(st0.mol, st0.active, st0.nelecas,
               ls=_column_ls(st0.mol, st0.mf.get_ovlp(), st0.active)
               if three else None)
    of = [m.of(st.ci) + ((m.parity(st.ci),) if three else ())
          for st in states]
    var = [m.purity(st.ci) for st in states]
    c = dict(certificate)
    c.update(_ranges(of, three))
    c["components"] = len(states)
    c["purity"] = (max(x[0] for x in var), max(x[1] for x in var))
    c["spread_meh"] = float(np.ptp([st.e_ref for st in states]) * 1e3)
    return c


ROUTE_READINGS = ("ortho", "residual", "eigvec", "core_leak", "closure",
                  "anisotropy", "foreign_below", "spin", "level_gap",
                  "level_below")


def route_readings(sol) -> dict:
    """The route's own readings a record keeps; the fresh solve's
    verdict on the level under its record name (``level``).

    Parameters
    ----------
    sol : the route's solution (``vv.routes.Solution``).
    """
    c = {k: sol.certificate.get(k) for k in ROUTE_READINGS}
    c["level"] = sol.certificate.get("level_tracked")
    return c


def require_certified_term(sol, term, n) -> dict:
    """THE TERM GATE on a solved state, before it is dumped or
    recorded: the route's certificate completed by the gate's own
    meters on the tracked roots (:func:`term_readings`), and every
    clause holding (the convergence, :func:`state_refusals`,
    :func:`identity_refusals`).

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
    TermRefused : a clause fails (the readings travel with it) -- the
        state is neither dumped nor recorded.
    ValueError : no declared term carries the key.
    """
    declared = [k for k, (name, key, count) in TERMS.items()
                if tuple(key) == tuple(term) and count == n]
    if not declared:
        raise ValueError(f"no declared term reads {tuple(term)} with "
                         f"{n} components")
    c = term_readings(sol.states, route_readings(sol), len(term) == 3)
    bad = (convergence_refusal(sol.conv) + state_refusals(c, fresh=True)
           + identity_refusals(term, n, c))
    if bad:
        raise TermRefused(declared[0], bad, c)
    return c


def write_refusal(path: Path, tag: str, refused: TermRefused,
                  identity: Identity) -> Path:
    """Record a refused state SEPARATELY -- never in the store: the
    tag, the failed clauses, the readings, the run's identity.

    Parameters
    ----------
    path : where the record goes (``<stem>.refused.json``).
    tag : the state's tag.
    refused : the gate's exception.
    identity : the run's :class:`Identity`.

    Returns
    -------
    ``path``.
    """
    path.write_text(json.dumps({
        "state": tag, "when": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "refusals": refused.refusals, "certificates": refused.certificates,
        "input_fingerprint": identity.input_fingerprint,
        "run_digest": identity.run_digest,
        "code_digest": identity.code_digest}, indent=1, default=str) + "\n")
    return path


# ------------------------------------------------------------------- the runs

@dataclass(frozen=True)
class Run:
    """One record's source.

    Attributes
    ----------
    tag : the record's key (a frozen level's: ``<window>/<term>`` and
        `` L1``, `` L2`` ... above its first level).
    term : the declared term (a key of :data:`TERMS`).
    solved_in : the window's own tag -- the state's own, or the window
        a level is frozen in.
    states : the roots: all of an optimized state; a frozen level's
        root 0.
    certificates : the gate's readings (an optimized state) or the
        level's identity readings (a frozen level).
    conv : the optimizer's convergence cell; None for a frozen level.
    frozen : a level frozen where it lies in a certified window.
    level : which complete level of the term, counted from below: the
        index of the level carrying the tracked roots in the converged
        window (an optimized state), the level's own (frozen).
    sol : the route's solution (an optimized state).
    """

    tag: str
    term: str
    solved_in: str
    states: list
    certificates: dict
    conv: str | None
    frozen: bool
    level: int | None
    sol: object = None


def dump(tag, sol, prefix=None) -> Path:
    """A certified state under its run's name (:func:`review_path`):
    the orbitals, every root's CI vector, the CAS energies, the
    partition, the convergence cell.

    Parameters
    ----------
    tag : the state's tag.
    sol : the route's solution.
    prefix : the run's output stem (default None: the canonical run).

    Returns
    -------
    The chkfile's path.
    """
    path = review_path(tag, prefix)
    st = sol.states[0]
    path.parent.mkdir(parents=True, exist_ok=True)
    lib.chkfile.save(str(path), "review/mo", np.asarray(st.mo_coeff))
    lib.chkfile.save(str(path), "review/ci",
                     np.asarray([s.ci for s in sol.states]))
    lib.chkfile.save(str(path), "review/e_cas",
                     np.asarray([s.e_cas for s in sol.states]))
    lib.chkfile.save(str(path), "review/ncas",
                     np.asarray([st.ncore, st.ncas, *st.nelecas]))
    lib.chkfile.save(str(path), "review/conv",
                     np.asarray([sol.conv], dtype="S"))
    return path


def load_review(tag, sub, prefix=None) -> tuple[list, str | None]:
    """The states a run dumped under its tag (:func:`dump`), rebuilt on
    the substrate: each root's CI vector on the orbitals it was solved
    in, with its CAS energy and the partition -- ready for the meters
    (no solver runs, nothing is priced).

    Parameters
    ----------
    tag : the state's tag.
    sub : the reference substrate (``vv.reference.Substrate``).
    prefix : the run's output stem (default None: the canonical run).

    Returns
    -------
    ``(states, conv)`` -- the roots as ``vv.routes.State`` objects, and
    the optimizer's convergence cell (None unless the run stored it).

    Raises
    ------
    FileNotFoundError : nothing is dumped under the tag.
    """
    path = review_path(tag, prefix)
    if not path.exists():
        raise FileNotFoundError(f"no state is dumped under {tag!r} at {path}")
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
    conv = lib.chkfile.load(str(path), "review/conv")
    if conv is not None:
        first = np.asarray(conv).ravel()[0]
        conv = first.decode() if isinstance(first, bytes) else str(first)
    return [State(mc, k) for k in range(len(e))], conv


def solve(sub, tag, identity: Identity, prefix=None) -> Run:
    """One state at its own constrained optimum, certified by the term
    gate before it is dumped.

    Parameters
    ----------
    sub : the reference substrate.
    tag : the state's tag (a key of :data:`STATES`).
    identity : the run's :class:`Identity` (the log's zero).
    prefix : the run's output stem (default None: the canonical run).

    Returns
    -------
    The :class:`Run`.

    Raises
    ------
    TermRefused : the gate refuses (nothing is dumped).
    """
    build, term_key, spin = STATES[tag]
    name, term, n = TERMS[term_key]
    t0 = time.time()
    sol = radial_sa(sub, build(sub), term, n, level=0, spin=spin,
                    strict=False, tie=True)
    c = sol.certificate
    e = np.array([st.e_ref for st in sol.states])
    print(f"===== {tag}: {name} | {n} components | {sol.conv} in "
          f"{time.time() - t0:.0f} s | E_CAS (term mean) "
          f"{(e.mean() - identity.e_rohf) * 1e3:+.3f} mEh, spread "
          f"{(e.max() - e.min()) * 1e3:.2e} | closure {c['closure']:.1e}, "
          f"anisotropy {c.get('anisotropy')}, purity {c.get('purity')}, "
          f"parity {c.get('parity')}, eigvec residual "
          f"{c.get('eigvec', float('nan')):.1e}, level tracked "
          f"{c.get('level_tracked')}, foreign below "
          f"{c.get('foreign_below')}", flush=True)
    c = require_certified_term(sol, term, n)
    path = dump(tag, sol, prefix)
    print(f"  certified: var L^2 {c['purity'][0]:.1e}, var S^2 "
          f"{c['purity'][1]:.1e}, spread {c['spread_meh']:.2e} mEh; "
          f"dumped {path}", flush=True)
    return Run(tag, term_key, tag, list(sol.states), c, sol.conv, False,
               c["level"], sol)


def frozen_levels(sub, run: Run, identity: Identity) -> list:
    """Every complete declared level of the state's converged window:
    root 0 of each, a state solved in that window (the orbitals held),
    carrying the level's identity readings from the cold solve.

    Parameters
    ----------
    sub : the reference substrate.
    run : the optimized state's :class:`Run`.
    identity : the run's :class:`Identity` (the log's zero).

    Returns
    -------
    One :class:`Run` per level, the declared terms in :data:`TERMS`
    order, each term's levels from below.
    """
    st0 = run.states[0]
    space = ActiveSpace(st0.mo_coeff, st0.ncore, st0.ncas, st0.nelecas)
    states, meters = _cold(sub, space, space.mo, FROZEN_ROOTS, parity=True)
    out = []
    for key, (name, term, n) in TERMS.items():
        for j, idx in enumerate(lev for lev in
                                term_levels(states, meters, term, n)
                                if len(lev) == n):
            out.append(Run(
                f"{run.tag}/{key}" + (f" L{j}" if j else ""), key, run.tag,
                [states[idx[0]]],
                {"components": n, **_ranges([meters[k] for k in idx], True),
                 "spread_meh": float(np.ptp([states[k].e_ref for k in idx])
                                     * 1e3)},
                None, True, j))
            print(f"  frozen in {run.tag}: {key} level {j}, roots "
                  f"{idx[0]}..{idx[-1]} at "
                  f"{(states[idx[0]].e_ref - identity.e_rohf) * 1e3:+.3f} mEh",
                  flush=True)
    return out


def certify(tags, prefix=None) -> int:
    """Re-meter the states a run dumped under ``tags`` with the gate's
    own instruments -- the wavefunctions AS STORED: every identity
    reading (:func:`term_readings`), the closure meter and the
    eigenvector residual taken again, each beside the store's own
    reading.  The fresh solve's verdict on the level is not re-read (it
    needs the solve): reported as stored, or as not stored -- never
    assumed.  No solver runs, nothing is priced, nothing is written.

    Parameters
    ----------
    tags : the states' tags.
    prefix : the run's output stem (default None: the canonical run:
        the rungs and the canonical store).

    Returns
    -------
    0 when every clause the stored wavefunctions can show holds on
    every tag, else 1.
    """
    sub = Substrate.load()
    store = Path(f"{prefix}.json") if prefix else OUT / f"{CANONICAL}.json"
    stored = ({r["state"]: r for r in json.loads(store.read_text())["records"]}
              if store.exists() else {})
    refused = 0
    for tag in tags:
        states, conv = load_review(tag, sub, prefix)
        term, n = TERMS[STATES[tag][1]][1:]
        old = stored.get(tag, {}).get("certificates") or {}
        c = term_readings(states, {
            "level": old.get("level"),
            "closure": max(window_closure(sub.mol, states[0].active).values()),
            "eigvec": residual_norm(states)}, len(term) == 3)
        bad = (state_refusals(c, fresh=False)
               + identity_refusals(term, n, c))
        refused += bool(bad)
        verdict = (f"level {c['level']} (as stored)" if c["level"] is not None
                   else "level verdict not stored (the run predates the gate)")
        print(f"===== {tag}: {c['components']} components, re-metered from "
              f"{review_path(tag, prefix).name}; conv {conv or 'not stored'} | "
              f"{verdict}\n"
              f"  L^2 {c['l2']}, S^2 {c['s2']}, parity {c.get('parity')}\n"
              f"  var L^2 {c['purity'][0]:.1e}, var S^2 {c['purity'][1]:.1e}, "
              f"spread {c['spread_meh']:.2e} mEh | closure {c['closure']:.1e}, "
              f"eigvec residual {c['eigvec']:.1e}\n"
              f"  as stored: parity {old.get('parity')}, purity {old.get('purity')}, "
              f"closure {old.get('closure')}, eigvec {old.get('eigvec')}"
              + ("" if not bad else "\n  NOT CERTIFIED: " + "; ".join(bad)),
              flush=True)
    print(f"\n  {len(tags) - refused} of {len(tags)} states clean on every "
          "clause the stored wavefunctions can show", flush=True)
    return 1 if refused else 0


def price(states, classes=False) -> dict:
    """E(2) of the given states with the window as solved: every state
    by the kernel; root 0 also by the class recipe.

    Parameters
    ----------
    states : the roots to price.
    classes : price root 0's eight Koopmans classes too.

    Returns
    -------
    ``{"e2": [Eh per state], "seconds": float[, "classes": {label:
    {"energy", "norm"}}, "class_sum": Eh]}``.
    """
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

def electrons_per_l(mol, active, dms, s) -> dict:
    """The electrons of the mean active 1-RDM on each angular momentum:
    ``Tr[rho_l S_l]`` with ``rho = C D C^T`` -- gauge-invariant inside
    an lm-resolved active span (for lm-pure columns, the diagonal sum
    over the l columns).

    Parameters
    ----------
    mol : the molecule (its AO rows' angular momenta).
    active : the active columns.
    dms : the active 1-RDMs to average.
    s : the AO overlap.

    Returns
    -------
    ``{l: electrons}``.
    """
    rows = l_per_row(mol)
    rho = active @ (sum(dms) / len(dms)) @ active.T
    return {l: float(np.real(np.trace(rho[np.ix_(idx, idx)]
                                      @ s[np.ix_(idx, idx)])))
            for l in sorted(set(rows.tolist()))
            for idx in [np.flatnonzero(rows == l)]}


def _rdm(st):
    """The state's spin-summed active 1-RDM."""
    return fci.direct_spin1.make_rdm1(st.ci, st.ncas, st.nelecas)


def record(identity: Identity, run: Run) -> dict:
    """One record: a state (at its own optimum, or a level frozen in a
    window) -- the run's identity, the provenance, every energy by its
    readout convention (:data:`READOUTS`, the per-root arrays beside; a
    frozen level has no term mean), root 0's Koopmans classes, the
    certificates.

    Parameters
    ----------
    identity : the run's :class:`Identity`.
    run : the :class:`Run`.

    Returns
    -------
    The record.
    """
    states, own = run.states, not run.frozen
    st0 = states[0]
    priced = price(states if own else [st0], classes=True)
    e2 = np.array(priced["e2"]) * 1e3
    e_cas = (np.array([st.e_ref for st in states]) - identity.e_rohf) * 1e3
    rec = {
        "input_fingerprint": identity.input_fingerprint,
        "run_digest": identity.run_digest,
        "code_digest": identity.code_digest,
        "pyscf": version("pyscf"),
        "reference_hash": identity.hashes[HASHED[0]],
        "basis_hash": identity.hashes[HASHED[1]],
        "ecp_hash": identity.hashes[HASHED[2]],
        "hamiltonian": HAMILTONIAN,
        "route": ROUTE,
        "partition_policy": POLICY,
        "state": run.tag,
        "term": run.term,
        "term_key": list(TERMS[run.term][1]),
        "solved_in": run.solved_in,
        "frozen": run.frozen,
        "level": run.level,
        "conv": run.conv,
        "resorted": resorted(st0),
        "e_cas_roots_meh": e_cas.tolist(),
        "e2_roots_meh": e2.tolist(),
        "e_cas_root0_meh": float(e_cas[0]),
        "e_cas_term_mean_meh": float(np.mean(e_cas)) if own else None,
        "e_cas_term_spread_meh": float(np.ptp(e_cas)) if own else None,
        "e2_root0_meh": float(e2[0]),
        "e2_term_mean_meh": float(e2.mean()) if own else None,
        "e2_term_spread_meh": float(np.ptp(e2)) if own else None,
        "total_root0_meh": float(e_cas[0] + e2[0]),
        "total_term_mean_meh": float(np.mean(e_cas + e2)) if own else None,
        "classes_meh": {k: v["energy"] * 1e3
                        for k, v in priced["classes"].items()},
        "class_norms": {k: v["norm"] for k, v in priced["classes"].items()},
        "electrons_per_l": electrons_per_l(st0.mol, st0.active, [_rdm(st0)],
                                           st0.mf.get_ovlp()),
        "natural_occupations": (ensemble_occupations(states).tolist()
                                if own else None),
        "certificates": dict(run.certificates),
    }
    rec["class_sum_meh"] = priced["class_sum"] * 1e3
    rec["class_sum_dev_meh"] = rec["class_sum_meh"] - rec["e2_root0_meh"]
    groups = {}
    for k, v in rec["classes_meh"].items():
        g = "no_inactive_hole" if k in NO_INACTIVE_HOLE else "with_inactive_hole"
        groups[g] = groups.get(g, 0.0) + v
    rec["perturber_groups_meh"] = groups
    g = rec["perturber_groups_meh"]
    print(f"  [{run.tag}] E_CAS {rec['e_cas_root0_meh']:+9.3f} | "
          f"E2 root 0 {rec['e2_root0_meh']:+9.3f} | "
          + (f"term mean {rec['e2_term_mean_meh']:+9.3f} (spread "
             f"{rec['e2_term_spread_meh']:.3f}) | " if own else "")
          + f"total root 0 {rec['total_root0_meh']:+9.3f}"
          + (f", term mean {rec['total_term_mean_meh']:+9.3f}" if own else "")
          + f" mEh | resorted {rec['resorted']} | class sum - kernel "
          f"{rec['class_sum_dev_meh']:+.1e} mEh | inactive hole "
          f"{g['with_inactive_hole']:+.3f} / none "
          f"{g['no_inactive_hole']:+.3f} ({priced['seconds']:.0f} s)",
          flush=True)
    return rec


# -------------------------------------------------------------- the comparisons

def _state(records, tag):
    """The record of a tag, or None.

    Parameters
    ----------
    records : the store's records.
    tag : a record's key.
    """
    return next((r for r in records if r["state"] == tag), None)


def _level(records, window, term, level):
    """The frozen level's record -- of ``term``, its ``level`` from
    below, frozen in the window ``window`` -- or None.

    Parameters
    ----------
    records : the store's records.
    window : the window's own tag.
    term : a key of :data:`TERMS`.
    level : the level's index from below.
    """
    return next((r for r in records if r["frozen"]
                 and r["solved_in"] == window and r["term"] == term
                 and r["level"] == level), None)


def readout_deltas(a: dict, b: dict) -> dict:
    """``b - a`` of E_CAS, E2 and total under each readout convention
    (:data:`READOUTS`), each from the records' matching quantities;
    None where a record carries none (a frozen level has no term mean).

    Parameters
    ----------
    a, b : records (``a`` is ``from``).

    Returns
    -------
    ``{"root0": {"e_cas", "e2", "total"}, "term_mean": {…}}`` -- mEh.
    """
    return {conv: {q: (None if a.get(f"{q}_{conv}_meh") is None
                        or b.get(f"{q}_{conv}_meh") is None
                        else b[f"{q}_{conv}_meh"] - a[f"{q}_{conv}_meh"])
                   for q in ("e_cas", "e2", "total")}
            for conv in ("root0", "term_mean")}


def comparison_compatible(a: dict, b: dict) -> None:
    """Refuse a delta between two records that do not share the
    provenance a partition-sensitive E(2) depends on
    (:data:`PROVENANCE`), or of which either is not a complete,
    certified term (:func:`refusals`).

    Parameters
    ----------
    a, b : records.

    Raises
    ------
    ValueError : a provenance key differs, or a record is refused.
    """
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


def deltas(records, a_tag, b_tag, same_term: bool) -> dict:
    """``b - a`` between two CERTIFIED optimized states that are
    comparable (and of one term where ``same_term``): E_CAS, E2 and
    total under each readout convention (:func:`readout_deltas`), both
    term keys and the orbital convention named.

    Parameters
    ----------
    records : the store's records.
    a_tag, b_tag : ``from`` and ``to``.
    same_term : whether the comparison is within one term.

    Returns
    -------
    ``{"from", "to", "same_term", "term_keys", "orbitals", "root0",
    "term_mean"}``.

    Raises
    ------
    ValueError : a frozen level is named (it is compared where it
        lies, in its window's table); a tag is not in the records; the
        records are not comparable; or ``same_term`` is claimed for
        two different terms.
    """
    a, b = (_state(records, tag) for tag in (a_tag, b_tag))
    if a is None or b is None:
        raise ValueError(f"{a_tag!r} or {b_tag!r} is not in the records")
    if a["frozen"] or b["frozen"]:
        raise ValueError(f"{a_tag!r} or {b_tag!r} is a frozen level: it is "
                         "compared where it lies, in its window's table")
    comparison_compatible(a, b)
    if same_term and a["term_key"] != b["term_key"]:
        raise ValueError(f"{a_tag!r} and {b_tag!r} are not the same term")
    return {"from": a_tag, "to": b_tag, "same_term": same_term,
            "term_keys": [a["term_key"], b["term_key"]],
            "orbitals": "own optima", **readout_deltas(a, b)}


def comparisons(records) -> list:
    """The declared comparisons (:data:`COMPARISONS`) whose both ends
    are optimized states of the records -- a view, never stored.

    Parameters
    ----------
    records : the store's records.

    Returns
    -------
    :func:`deltas` per declared pair present.
    """
    own = {r["state"] for r in records if not r["frozen"]}
    return [deltas(records, a, b, same)
            for a, b, same in COMPARISONS if {a, b} <= own]


# ------------------------------------------------------------------ renders

def _both(meh, fmt="{:+.3f} / {:+.4f}") -> str:
    """One quantity in the page's slash form: mEh / eV.

    Parameters
    ----------
    meh : the quantity, mEh (None: a dash).
    fmt : its format (the mEh value, then the eV value).
    """
    return "—" if meh is None else fmt.format(meh, meh * EH_EV / 1e3)


def _sci(v, fmt=".1e"):
    """One reading in scientific notation (None: a dash)."""
    return "—" if v is None else format(v, fmt)


def _ev(x):
    """mEh to eV (None stays)."""
    return None if x is None else x * EH_EV / 1e3


def page(meta: dict, records: list) -> str:
    """The Markdown page of a store: the states at their own optima
    with the gate's readings; the matched comparisons, each readout
    convention its own row; root 0's eight Koopmans classes; the levels
    of the parent's window against the parent, root 0 against root 0.

    Parameters
    ----------
    meta : the store's meta.
    records : the store's records (schema 2).

    Returns
    -------
    The page.
    """
    own = [r for r in records if not r["frozen"]]
    parent = _state(records, SHOWN_WINDOW)
    lines = [
        "# U14e -- the term-resolved correlation read", "",
        f"Generated {meta['when']} by `scripts/u14e/u14e_correlation.py` "
        f"(pyscf {meta['pyscf']}; m-tied windows; run digest "
        f"`{meta['run_digest'][:16]}`, code `{meta['code_digest'][:16]}`).  "
        "mEh against the ROHF rung / eV.  `E_CAS` is a certified state's "
        "energy; `E2` the strongly contracted NEVPT2 correction with the "
        "window as solved; neither is a static or a dynamic correlation "
        "energy.  The readouts are kept apart: root 0 against root 0, or "
        "the term mean of the per-root totals.  Every class sum reproduces "
        f"the kernel within {max(abs(r['class_sum_dev_meh']) for r in records):.0e} mEh; "
        "PySCF's prelude would re-partition at most "
        f"{max(r['resorted'] for r in records)} active orbital(s) "
        "(`resorted`).  The records: this page's store.", ""]
    if own:
        # the electrons per l: string keys from the store, ints in memory
        shells = sorted({str(k) for r in own for k in r["electrons_per_l"]},
                        key=int)
        lines += ["**The states at their own optima**", "",
                  "| state | term | E_CAS | E2 (spread) | total, root 0 | "
                  f"total, term mean | {' / '.join('spdfghiklmno'[int(k)] for k in shells)} "
                  "electrons | closure | purity (var L², S²) | parity | "
                  "residual | level | other-spin roots below |",
                  "|---|---|---:|---|---:|---:|---|---:|---|---|---:|---:|---|"]
        for r in own:
            c = r["certificates"]
            e = {str(k): v for k, v in r["electrons_per_l"].items()}
            fb = c.get("foreign_below")
            lines.append(
                f"| `{r['state']}` | {TERMS[r['term']][0]} | "
                f"{_both(r['e_cas_root0_meh'])} "
                f"| {_both(r['e2_term_mean_meh'])} ({r['e2_term_spread_meh']:.3f}) "
                f"| {_both(r['total_root0_meh'])} | {_both(r['total_term_mean_meh'])} "
                f"| {' / '.join(f'{e[k]:.2f}' for k in shells)} | "
                f"{_sci(c.get('closure'))} | "
                f"{_sci((c.get('purity') or (None,))[0])}, "
                f"{_sci((c.get('purity') or (None, None))[1])} | "
                f"{_sci((c.get('parity') or (None,))[0], '+.4f')} | "
                f"{_sci(c.get('eigvec'))} | "
                f"{'—' if c.get('level') is None else c['level']} | "
                f"{'—' if fb is None else f'{fb[0]}, ' + ('—' if fb[1] != fb[1] else _both(fb[1], '{:.3f} / {:+.4f}'))} |")
    lines += ["", "**The matched comparisons (`to` minus `from`; each "
              "readout convention its own row; own optima)**", "",
              "| from | to | same term | readout | ΔE_CAS | ΔE2 | Δtotal |",
              "|---|---|---|---|---:|---:|---:|"]
    for d in comparisons(records):
        for conv in ("root0", "term_mean"):
            lines.append(
                f"| `{d['from']}` | `{d['to']}` | "
                f"{'yes' if d['same_term'] else 'no (a term gap)'} | {conv} | "
                f"{_both(d[conv]['e_cas'])} | {_both(d[conv]['e2'])} | "
                f"{_both(d[conv]['total'])} |")
    lines += ["", "Every comparison passed `comparison_compatible` (one "
              "provenance; both certified).", ""]
    # the levels of the parent's window (its own first level included,
    # as the classes are re-read there)
    shown = [r for r in records if r["frozen"] and r["solved_in"] == SHOWN_WINDOW]
    lines += ["**The eight Koopmans classes of root 0 (mEh; the norm in "
              "brackets) -- a partition of the PERTURBER SPACE, not of a "
              "physical correlation energy**", "",
              "| state | " + " | ".join(CLASSES)
              + " | sum | with inactive hole | without |",
              "|---|" + "---:|" * (len(CLASSES) + 3)]
    for r in own + shown:
        g = r["perturber_groups_meh"]
        cells = " | ".join(f"{r['classes_meh'][k]:+8.3f} "
                           f"({r['class_norms'][k]:.4f})" for k in CLASSES)
        lines.append(f"| `{r['state']}` | {cells} | {r['class_sum_meh']:+8.3f} | "
                     f"{g['with_inactive_hole']:+8.3f} | "
                     f"{g['no_inactive_hole']:+8.3f} |")
    if parent is not None:
        levels = [r for r in shown
                  if not (r["term"] == parent["term"]
                          and r["level"] == parent["level"])]
        if levels:
            lines += ["", f"**The levels of `{SHOWN_WINDOW}` (the parent's "
                          "own window), root 0 frozen where it lies against "
                          "the parent's root 0**", "",
                      "| level | E_CAS | E2 | total |", "|---|---:|---:|---:|"]
            for r in levels:
                lines.append(
                    f"| `{r['state']}` | "
                    f"{_both(r['e_cas_root0_meh'] - parent['e_cas_root0_meh'])} | "
                    f"{_both(r['e2_root0_meh'] - parent['e2_root0_meh'])} | "
                    f"{_both(r['total_root0_meh'] - parent['total_root0_meh'])} |")
        gaps = []
        for w in sorted({r["solved_in"] for r in records if r["frozen"]}):
            seven, five = (_level(records, w, "7Mo", 0),
                           _level(records, w, parent["term"], parent["level"]))
            if seven is not None and five is not None:
                gaps.append(f"`{w}` {_both(seven['total_root0_meh'] - five['total_root0_meh'], '{:+.2f} / {:+.3f}')}")
        if gaps:
            lines += ["", "7M° minus 5L° in the root-0 totals, both frozen "
                      "in one window: " + "; ".join(gaps) + "."]
    lines.append("")
    return "\n".join(lines)


def csv_rows(records: list) -> list[list]:
    """The CSV rows of a store (its header first): every energy by its
    readout convention, the spreads, the eV of the root-0 quantities,
    the re-partition count, the class-sum deviation and the classes.

    Parameters
    ----------
    records : the store's records.

    Returns
    -------
    The rows.
    """
    ev = _ev
    header = (["state", "term", "solved_in", "frozen", "level"]
              + [f"{q}_{c}_meh" for q, c in READOUTS]
              + ["e_cas_term_spread_meh", "e2_term_spread_meh",
                 "e_cas_root0_ev", "e2_root0_ev", "total_root0_ev",
                 "total_term_mean_ev", "resorted", "class_sum_dev_meh"]
              + list(CLASSES))
    return [header] + [
        [r["state"], r["term"], r["solved_in"], r["frozen"], r["level"]]
        + [r[f"{q}_{c}_meh"] for q, c in READOUTS]
        + [r["e_cas_term_spread_meh"], r["e2_term_spread_meh"],
           ev(r["e_cas_root0_meh"]), ev(r["e2_root0_meh"]),
           ev(r["total_root0_meh"]), ev(r["total_term_mean_meh"]),
           r["resorted"], r["class_sum_dev_meh"]]
        + [r["classes_meh"][k] for k in CLASSES]
        for r in records]


def write_tables(table: Path, csvt: Path, text: str, rows: list[list]) -> None:
    """The page and the CSV rows to their two files.

    Parameters
    ----------
    table, csvt : the two files.
    text : the page (:func:`page`).
    rows : the rows (:func:`csv_rows`).
    """
    table.write_text(text)
    with csvt.open("w", newline="") as fh:
        csv.writer(fh).writerows(rows)


# ------------------------------------------------- the certified rerun's question

def reproduction(new: dict, archived: dict) -> tuple[str, bool]:
    """Does a certified store reproduce the archived one?  Per record
    present in both (by its key): E_CAS (root 0), E(2) -- root 0 and
    the term mean -- and the root-0 total, each against its band
    (:data:`REPRODUCTION_TOL`); the electrons per l; and root 0's eight
    classes, REPORTED against the E(2) floor (a class may move while
    the sum stands).  The archived store (schema 1: ``e_cas_meh`` is
    root 0) is read, never rendered.

    Parameters
    ----------
    new : the certified store (schema 2).
    archived : the archived store.

    Returns
    -------
    ``(the report, reproduced)`` -- reproduced when every banded
    quantity of every common record is within its band.
    """
    old = {r["state"]: r for r in archived["records"]}
    t = REPRODUCTION_TOL
    lines = [
        "# Does the certified rerun reproduce the archived store?", "",
        f"New run: run digest `{new['meta']['run_digest'][:16]}`, code "
        f"`{new['meta']['code_digest'][:16]}`, pyscf {new['meta']['pyscf']}.  "
        "Archived run: `"
        f"{(archived['meta'].get('run_hash') or archived['meta'].get('run_digest') or '?')[:16]}`, "
        f"pyscf {archived['meta']['pyscf']}.", "",
        f"Bands (mEh): E_CAS {t['e_cas_root0_meh']:g} (1e-07 Eh -- the "
        "basin's reproducibility); E(2) and the totals 0.1 (the "
        "instrument's floor); the electrons per l "
        f"{t['electrons_per_l']:g}.  The classes are reported against "
        "the floor, not banded.", "",
        "| state | quantity | new | archived | difference | band | verdict |",
        "|---|---|---:|---:|---:|---:|---|"]
    compared = outside = 0
    for r in new["records"]:
        o = old.get(r["state"])
        if o is None:
            continue
        rows = []
        for q, label in (("e_cas_root0_meh", "E_CAS, root 0"),
                         ("e2_root0_meh", "E2, root 0"),
                         ("e2_term_mean_meh", "E2, term mean"),
                         ("total_root0_meh", "total, root 0")):
            # root-0 E_CAS is ``e_cas_meh`` in the archived store
            x = (o.get("e_cas_root0_meh", o.get("e_cas_meh"))
                 if q == "e_cas_root0_meh" else o.get(q))
            rows.append((label, r.get(q), x, t[q]))
        for l in sorted(r["electrons_per_l"], key=int):
            rows.append((f"electrons, l = {l}", r["electrons_per_l"][l],
                         o["electrons_per_l"].get(str(l),
                                                  o["electrons_per_l"].get(l)),
                         t["electrons_per_l"]))
        for label, y, x, band in rows:
            if x is None or y is None:
                continue
            d, compared, ok = y - x, compared + 1, abs(y - x) <= band
            outside += not ok
            lines.append(f"| `{r['state']}` | {label} | {y:+.6f} | {x:+.6f} "
                         f"| {d:+.2e} | {band:g} | "
                         f"{'within' if ok else 'OUTSIDE'} |")
    lines += ["", "**Root 0's eight classes (mEh), the new run against "
              "the archived**", "",
              "| state | class | new | archived | difference |",
              "|---|---|---:|---:|---:|"]
    for r in new["records"]:
        o = old.get(r["state"])
        if o is None:
            continue
        for k in CLASSES:
            lines.append(f"| `{r['state']}` | `{k}` | {r['classes_meh'][k]:+.3f} "
                         f"| {o['classes_meh'][k]:+.3f} | "
                         f"{r['classes_meh'][k] - o['classes_meh'][k]:+.2e} |")
    lines += ["", f"**{'Reproduced' if not outside else 'NOT reproduced'}**: "
              f"{compared - outside} of {compared} banded quantities within "
              "their band.", ""]
    return "\n".join(lines), not outside


def compare(prefix, archived=None) -> int:
    """The certified rerun's question, asked of a prefixed run's store:
    does it reproduce the archived store?  (:func:`reproduction`.)  The
    new store is validated first -- an uncertified one is refused, not
    compared; the report is printed and written beside the run as
    ``<prefix>.compare.md``.

    Parameters
    ----------
    prefix : the run's output stem.
    archived : the archived store's path (default: the canonical
        store).

    Returns
    -------
    0 when reproduced, else 1.

    Raises
    ------
    ValueError : the new store does not validate.
    """
    new = json.loads(Path(f"{prefix}.json").read_text())
    validate_store(new["meta"], new["records"])
    old = json.loads(Path(archived or OUT / f"{CANONICAL}.json").read_text())
    report, ok = reproduction(new, old)
    out = Path(f"{prefix}.compare.md")
    out.write_text(report)
    print(report, flush=True)
    print(f"  written {out}", flush=True)
    return 0 if ok else 1


# -------------------------------------------------------------------- the store

def validate_store(meta: dict, records: list) -> None:
    """Refuse a store before anything is written or rendered: a record
    that fails the term gate (:func:`refusals`); records of more than
    one provenance (:data:`PROVENANCE`), or other than the run's (the
    meta's hashes and digests); a partition policy other than the
    declared one; a class sum off its kernel; a frozen level whose
    window's own state is not in the store.

    Parameters
    ----------
    meta : the store's meta.
    records : the store's records.

    Raises
    ------
    ValueError : every failed clause is listed.
    """
    errors = []
    if meta.get("schema") != SCHEMA:
        errors.append(f"schema {meta.get('schema')!r}, not {SCHEMA}")
    keys = [r.get("state") for r in records]
    if len(set(keys)) != len(keys):
        errors.append("duplicate state key")
    own = {r.get("state") for r in records if r.get("frozen") is False}
    for r in records:
        try:
            errors += [f"{r.get('state')}: {e}" for e in refusals(r)]
        except KeyError as missing:
            errors.append(f"{r.get('state')}: not a schema-{SCHEMA} record "
                          f"(no {missing.args[0]!r})")
        if not abs(r.get("class_sum_dev_meh", float("nan"))) <= CLASS_TOL:
            errors.append(f"{r.get('state')}: the class sum misses the "
                          f"kernel by {r.get('class_sum_dev_meh')} mEh")
        if r.get("frozen") and r.get("solved_in") not in own:
            errors.append(f"{r.get('state')}: frozen in "
                          f"{r.get('solved_in')!r}, which the store does "
                          f"not certify")
    for key in PROVENANCE:
        if len({json.dumps(r.get(key), sort_keys=True) for r in records}) > 1:
            errors.append(f"the records differ in {key}")
    if records:
        first = records[0]
        for key, rel in zip(("reference_hash", "basis_hash", "ecp_hash"),
                            HASHED):
            if first.get(key) != meta.get("hashes", {}).get(rel):
                errors.append(f"the records' {key} is not the run's")
        for key in ("code_digest", "run_digest", "input_fingerprint"):
            if first.get(key) != meta.get(key):
                errors.append(f"the records' {key} is not the run's")
        if first.get("partition_policy") != POLICY:
            errors.append(f"the records' partition policy "
                          f"{first.get('partition_policy')!r} is not "
                          f"{POLICY!r}")
    if errors:
        raise ValueError("refused:\n  " + "\n  ".join(errors))


def write_store(paths, meta: dict, records: list) -> None:
    """The ONE writer: a validated store and its two tables.

    Parameters
    ----------
    paths : ``(store, table, csv)`` (:func:`output_paths`).
    meta, records : the store.

    Raises
    ------
    ValueError : :func:`validate_store` refuses (nothing is written).
    """
    validate_store(meta, records)
    store, table, csvt = paths
    text, rows = page(meta, records), csv_rows(records)
    store.parent.mkdir(parents=True, exist_ok=True)
    store.write_text(json.dumps({"meta": meta, "records": records},
                                indent=1) + "\n")
    write_tables(table, csvt, text, rows)


# --------------------------------------------------------------------- main

def _commit() -> str:
    """The revision the run executes on (``unknown`` outside a
    repository)."""
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=HOME,
                              capture_output=True, text=True,
                              check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def main(argv=None) -> int:
    """The command line.

    A run solves the states -- the full campaign writes the canonical
    store, anything else needs ``--output-prefix``; ``--render`` redraws
    a validated store's tables (the archived schema-1 store is not
    rendered); ``--certify`` re-meters dumped wavefunctions;
    ``--compare`` asks the certified rerun's question of a prefixed
    run.

    Returns
    -------
    The exit status.
    """
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--states", nargs="+", default=list(STATES),
                   choices=list(STATES),
                   help="the states to solve or re-meter (default: all)")
    p.add_argument("--output-prefix", default=None,
                   help="write <prefix>.json/.md/.csv and <prefix>_<tag>.chk "
                        "-- files that must be new or untracked -- instead "
                        "of the canonical files")
    p.add_argument("--render", action="store_true",
                   help="re-render the tables from the store; no calculation")
    p.add_argument("--certify", action="store_true",
                   help="re-meter the dumped wavefunctions with the gate's "
                        "instruments; no calculation, nothing written")
    p.add_argument("--compare", action="store_true",
                   help="does the prefixed run's store reproduce the "
                        "archived store? (needs --output-prefix)")
    p.add_argument("--archived", default=None,
                   help="the archived store for --compare (default: the "
                        "canonical store)")
    a = p.parse_args(argv)
    if a.certify:
        return certify(a.states, a.output_prefix)
    if a.compare:
        if a.output_prefix is None:
            p.error("--compare needs --output-prefix: the run to judge")
        return compare(a.output_prefix, a.archived)
    paths = output_paths(a.states, a.output_prefix)     # before anything runs
    store_path, table, csvt = paths
    if a.render:
        store = json.loads(store_path.read_text())
        if store["meta"].get("schema") != SCHEMA:
            sys.exit(f"{store_path} is the archived schema-1 store: it "
                     "predates the term gate and is not rendered -- its "
                     "tables are the archived render (git history); a "
                     f"certified run writes schema {SCHEMA}")
        validate_store(store["meta"], store["records"])
        write_tables(table, csvt, page(store["meta"], store["records"]),
                     csv_rows(store["records"]))
        print(f"  rendered {table.name}, {csvt.name} from {store_path}",
              flush=True)
        return 0
    t_all = time.time()
    sub = Substrate.load()
    hashes = {rel: _sha(rel) for rel in HASHED}
    code = code_digest()
    fed, dig = fingerprints(hashes, a.states, code)
    identity = Identity(rohf_energy(), hashes, fed, dig, code)
    runs = []
    for tag in a.states:
        try:
            runs.append(solve(sub, tag, identity, a.output_prefix))
        except TermRefused as refused:
            stem = a.output_prefix if a.output_prefix is not None else OUT / CANONICAL
            path = write_refusal(Path(f"{stem}.refused.json"), tag,
                                 refused, identity)
            print(f"===== {tag} REFUSED -- recorded in {path}; the "
                  "campaign stops, nothing is published", flush=True)
            return 1
    print("\n===== every complete declared level of each optimized window, "
          "priced where it lies =====", flush=True)
    frozen = [lev for run in runs for lev in frozen_levels(sub, run, identity)]
    print("\n===== the records =====", flush=True)
    records = [record(identity, run) for run in runs + frozen]
    print("\n===== the matched comparisons (mEh / eV; to minus from; each "
          "readout its row) =====", flush=True)
    for d in comparisons(records):
        for conv in ("root0", "term_mean"):
            print(f"  {d['from']:12s} -> {d['to']:12s} [{conv}] dE_CAS "
                  f"{_both(d[conv]['e_cas'])} | dE2 {_both(d[conv]['e2'])} | "
                  f"d_total {_both(d[conv]['total'])}", flush=True)
    meta = {"schema": SCHEMA,
            "when": time.strftime("%Y-%m-%dT%H:%M:%S"),
            "pyscf": version("pyscf"), "numpy": version("numpy"),
            "python": platform.python_version(), "commit": _commit(),
            "command": " ".join(sys.argv), "settings": run_settings(a.states),
            "hashes": hashes, "input_fingerprint": fed, "run_digest": dig,
            "code_digest": code, "e_rohf": identity.e_rohf,
            "seconds": time.time() - t_all}
    write_store(paths, meta, records)
    print(f"\n  store {store_path}, table {table}, csv {csvt}; "
          f"{time.time() - t_all:.0f} s in all", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
