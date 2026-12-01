"""The routes: what runs on an active space and what comes out.

THE RULE.  A route solves, and returns states that carry the orbitals
their CI vectors were solved in.  A :class:`State` is assembled only
inside this module, from one solve; no caller hands in orbitals and
vectors separately -- so the inconsistent pair that once mispriced
six table rows (the CI vectors of the CONVERGED window placed on the
START window's columns, a non-orthonormal set) cannot be built.  On
birth every solution takes its certificate (:func:`assert_consistent`).

Two route families, deliberately different instruments.  The FREE
routes are PySCF-direct -- plain CASCI / CASSCF / state average on
the C1 reference, and ONLY there: on a symmetry-tagged substrate
PySCF's symmetry-adapted classes pin the FCI to one irrep, a
different calculation (the free routes refuse it).  They are the
independent anchor.  The PINNED routes are the production wiring
(marked: under test) -- one ``wfnsym``-pinned solver per D2h
component of the term, on the D2h-tagged wrapper.  The
free readout has the shape of PySCF's own recommendation for a
state-averaged wavefunction (``examples/mrpt/41-for_state_average.py``):
optimize, then a multi-root CASCI on the converged orbitals.

THE RADIAL ROUTE (:func:`radial_sa`) is the state average CONSTRAINED
to the window's composition: the production driver
(``atomterm.casscf.constrained_casscf``) on the window's lm-pure
sector basis, under the radial mask -- a rotation only within an
(l, member) sector, the core frozen.  The free state average does not
keep a composition: given empty non-f orbitals it rotates them into f
(observed: an s and a p channel of the U14e base converge with
f-weight 0.999..1.000, the term's roots splitting by 0.4..1.3 mEh).
The route is seeded and checked, because a state average of ``nroots``
LOWEST roots can track the wrong set:
  - a cold Davidson solve can MISS components of an exactly
    degenerate term -- its P-space guess does not cover every M_L
    block (observed in closed U14e windows: 14 of 17 with 17 roots,
    16 of 17 with 30); the cold solves here are outright
    diagonalizations up to ``FULL_DIM`` determinants, and the seed is
    read wider than the term (:func:`term_seed`);
  - a warm-started solve keeps tracking a set it is given even when
    the window holds lower states (observed: a 5f^2 6d^2 term tracked
    30 mEh above lower states of its own window); at convergence a
    fresh wider solve must show the tracked roots as one degenerate
    level of the term, at the tracked energy.
That last check has two forms.  STRICT (the table's ground-term rows):
the tracked level must be the window's LOWEST -- no state lies below
it.  An EXCITED term (``strict=False``): the tracked level is the
term's ``level``-th from below (``level=0``, its lowest; a second 5L
of another configuration is ``level=1``), the states below it are
disclosed, never refused, and so is what the tracking ENDS on: the
seed's level is where the tracking starts; a fresh solve of the
converged window reports the term's roots at the tracked energy and
the index of the complete level among them, if the tracked roots are
one (another configuration of the term may have overtaken them; a
split or a mixed level is reported as such).  A term is identified by
its (<L^2>, <S^2>) or -- where two configurations of one term share
them -- by (<L^2>, <S^2>, parity): the three-key form meters the
parity of every root the cold solves read (two levels of one term are
then two TERMS, and the seed picks the right one).

THE HELD ROUTE (``spin=`` on :func:`radial_sa`): a term that is not
the lowest of its window -- another SPIN lies below -- is held by its
spin.  The state average is solved with PySCF's spin-penalized FCI
(``fci.addons.fix_spin``): the other spins sit
``SPIN_SHIFT * (S'(S'+1) - S(S+1))`` Eh up, and since ``[H, S^2] = 0``
the held vectors are eigenstates of the PLAIN Hamiltonian too (the
penalty contributes exactly 0 to an S-pure root, so the ensemble
energy is the plain one).  The readout runs with the same held solver
-- a plain warm start would follow a lower level within reach -- and
the states are then REBOUND onto a plain CASCI object: the birth
certificate (:func:`assert_consistent`, the plain expectation) is the
plainness proof, and NEVPT2 prices the plain object only.  The trap
check counts BELOW only the roots of the term's own spin; the
other-spin roots under the tracked level are disclosed as
``foreign_below``.  The hold is declared for the sector's LOWEST spin
(``S = Ms``) only: there PySCF's linear penalty is exact (every other
spin of the sector sits above the target); below another target the
sector would hold lower spins, which the linear form pushes DOWN.

Layering
--------
:class:`State` / :class:`Solution` / :class:`PricedState` /
:class:`Priced` -- the vocabulary; :func:`assert_consistent` -- the
birth certificate; ``free_*`` / ``pinned_*`` / :func:`radial_sa` --
the routes; :func:`held_solver` -- the spin hold; ``_optimize`` /
``_readout`` / ``_born`` / ``_pinned_states`` / ``_cold`` -- the
births and the seeds' instrument; :func:`term_levels` /
``_term_spectrum`` / :func:`term_seed` -- the levels of a term in a
solved window; ``_cold_enough`` / ``_trap`` / ``_tracked_level`` --
the trap check.
"""

import os
from dataclasses import dataclass, replace

import numpy as np
from pyscf import ao2mo, fci, mcscf
from pyscf.fci import cistring

from atomterm.casscf import (constrained_casscf, irrep_solvers,
                             run_irrep_casci, run_irrep_sa)
from atomterm.core import closed_shell_core_energy
from atomterm.detbasis import sector_dimension
from atomterm.irreps import orb_irreps
from atomterm.operators import active_space_integrals, window_closure
from atomterm.windows import lowdin, mask_radial_rotations

from vv.meters import Meters
from vv.pricing import price_classes, price_pyscf, resorted
from vv.windows import (ActiveSpace, lm_basis, lm_labels, orthonormalize,
                        tie_radials)
from vv.table import Route, Row, conv_of, fmt_range

# the optimizer budget (the user's directive: "enable even 200 iters")
# -- 4x PySCF's default 50-macro cap; the deep draws need it (observed:
# 192 macro cycles at one (6,13) draw)
BUDGET = {"max_cycle_macro": 200}
ORTHO_TOL = 1e-8     # max|C^T S C - I| of the orbitals a solution carries
EIGENPAIR_TOL = 1e-7  # Eh; |<Psi|H|Psi> - e_cas| of a consistent state
                    # (observed on consistent states: ~1e-12)
SEED_MARGIN = 13     # the extra roots of the cold solve a state average
                     # is seeded from -- enough to see the window's next
                     # levels beside the term
SEED_DEV = 1e-4      # a seed root's distance to the term's (<L^2>, <S^2>)
LEVEL_TOL = 1e-3     # mEh: the spread of the tracked term's roots in the
                     # fresh solve (a closed window's term: <= 2e-4)
TRAP_TOL = 1e-6      # Eh: the tracked ensemble against the fresh solve's
                     # lowest level (observed <= 2e-9 when they agree)
NEAR_TOL = 1.0       # mEh: the fresh solve's roots of the term this close to
                     # a tracked ensemble are its picture
FULL_DIM = 20000    # determinants: up to this sector size a cold solve is
                     # PySCF's outright diagonalization (every determinant
                     # in its P-space; ncas 27 in the (4, 0) sector) --
                     # above it a Davidson again, which may miss a
                     # component of an exactly degenerate term


DENSE_SHARE = 0.25  # the share of the available memory an exact readout
                    # (the dense Hamiltonian and LAPACK's workspace) may take
SPIN_SHIFT = 1.0    # Eh per unit of S^2 - S(S+1): the held solver's
                   # penalty -- in the (5, 1) sector the septet sits
                   # 1.0 * (12 - 6) = 6 Eh above the held quintet


# ------------------------------------------------------------ the vocabulary

@dataclass(frozen=True)
class State:
    """One CI root on the orbitals it was solved in -- the unit the
    pricing and the meters consume.

    ``mc`` is NEVPT's own input: a kernel-ready CASCI object carrying
    the full MO matrix (the partition layout [core | active |
    virtual]), the CI roots and the CAS energies.  ``root`` selects
    one of them; ``irrep`` names the pinned block's D2h component
    (None on the free routes).
    """

    mc: object
    root: int = 0
    irrep: str | None = None

    @property
    def mol(self):
        return self.mc._scf.mol

    @property
    def mf(self):
        return self.mc._scf

    @property
    def mo_coeff(self) -> np.ndarray:
        return np.asarray(self.mc.mo_coeff)

    @property
    def ncore(self) -> int:
        return int(self.mc.ncore)

    @property
    def ncas(self) -> int:
        return int(self.mc.ncas)

    @property
    def nelecas(self) -> tuple[int, int]:
        return tuple(int(x) for x in self.mc.nelecas)

    @property
    def active(self) -> np.ndarray:
        """The active block -- the columns this root was solved in."""
        return self.mo_coeff[:, self.ncore:self.ncore + self.ncas]

    @property
    def core(self) -> np.ndarray:
        return self.mo_coeff[:, :self.ncore]

    @property
    def ci(self) -> np.ndarray:
        """The root's CI vector, PySCF order and shape (nsa, nsb)."""
        c = self.mc.ci
        if isinstance(c, np.ndarray) and c.ndim == 2:   # nroots == 1
            return c
        return np.asarray(c[self.root])

    @property
    def e_cas(self) -> float:
        return float(np.atleast_1d(np.asarray(self.mc.e_cas)).ravel()[self.root])

    @property
    def e_ref(self) -> float:
        """The root's total energy: ``e_cas`` plus the solution's core
        bookkeeping (the first root's total minus its CAS energy)."""
        cas = np.atleast_1d(np.asarray(self.mc.e_cas)).ravel()
        tot0 = float(np.atleast_1d(np.asarray(self.mc.e_tot)).ravel()[0])
        return self.e_cas + (tot0 - float(cas[0]))


@dataclass(frozen=True)
class Solution:
    """What one route returns.

    ``states`` -- the roots in the readout's order (on the free routes
    the single, or the lowest, root is the table's); ``conv`` -- the
    conv cell; ``ensemble`` -- the optimizer's ensemble energy on the
    state-averaged routes, else None; ``certificate`` -- the birth
    certificate's readings (:func:`assert_consistent`, plus the
    route's own: ``core_leak``; on the pinned SA also ``ortho_in``,
    ``readout_shift``, ``ensemble_dev``).
    """

    route: Route
    method: str
    states: tuple[State, ...]
    conv: str
    ensemble: float | None = None
    certificate: dict | None = None

    @property
    def nroots(self) -> int:
        return len(self.states)

    def meters(self, roots=None) -> tuple[tuple[float, float], ...]:
        """(<<L^2>>, <<S^2>>) per declared root (default: all), one
        meter per distinct orbital set."""
        return tuple(self._per_state(roots, lambda st, m: m.of(st.ci)))

    def price(self, roots=None, how: str | None = None) -> "Priced":
        """Price and meter the declared roots (default: all).

        Parameters
        ----------
        roots : the declared root indices (default: all).
        how : ``"pyscf"`` -- PySCF's own kernel (the free routes'
            pricer, the external anchor); ``"classes"`` -- the
            engine's recipe with the Koopmans class breakdown (the
            pinned route's pricer).  Default: the route's own.
        """
        pricer = _PRICERS[how] if how else _PRICERS[self.route]

        def one(st, m):
            if pricer is price_pyscf:
                return price_pyscf(st), None, *m.of(st.ci), resorted(st)
            row = pricer(st)
            return row.e_corr, tuple(row.classes), *m.of(st.ci), resorted(st)

        return Priced(self, tuple(PricedState(st, *val)
                                  for st, val in zip(self._selected(roots),
                                                     self._per_state(roots, one))))

    def _selected(self, roots):
        idx = range(self.nroots) if roots is None else roots
        return [self.states[k] for k in idx]

    def _per_state(self, roots, f):
        meters, out = {}, []
        for st in self._selected(roots):
            m = meters.get(id(st.mo_coeff))
            if m is None:
                m = meters[id(st.mo_coeff)] = Meters(st.mol, st.active, st.nelecas)
            out.append(f(st, m))
        return out


@dataclass(frozen=True)
class PricedState:
    """One priced, metered root: E(2) in Eh, the Koopmans class rows
    (None through PySCF's kernel), <<L^2>>, <<S^2>>, and ``resorted``
    -- how many empty active orbitals the pricing prelude re-partitions
    with the virtuals (:func:`vv.pricing.resorted`; 0 when the priced
    partition is the solved window)."""

    state: State
    e2: float
    classes: tuple | None
    l2: float
    s2: float
    resorted: int = 0

    @property
    def e_total(self) -> float:
        return self.state.e_ref + self.e2


@dataclass(frozen=True)
class Priced:
    """A solution with its declared roots priced and metered."""

    solution: Solution
    states: tuple[PricedState, ...]

    @property
    def e2(self) -> list[float]:
        return [s.e2 for s in self.states]

    @property
    def l2(self) -> list[float]:
        return [s.l2 for s in self.states]

    @property
    def s2(self) -> list[float]:
        return [s.s2 for s in self.states]

    @property
    def resorted(self) -> int:
        """The largest :attr:`PricedState.resorted` over the states (0:
        every priced partition is the solved window)."""
        return max((s.resorted for s in self.states), default=0)

    def row(self, cas: str, note: str = "", route: Route | None = None) -> Row:
        """The table row, in the route's own convention: a free row
        carries the first priced root; a pinned row carries the mean
        over the term's component blocks (E_method: the optimizer's
        ensemble energy).

        Parameters
        ----------
        note : the row's footnote marker (``vv.table.NOTES``).
        route : the table column the row enters (default: the
            solution's own route -- a term-resolved solution of the
            constrained route may be filed under ``held@pur``).
        """
        sol = self.solution
        route = route or sol.route
        cells = (fmt_range(self.l2), f"{max(self.s2):.4f}")
        if sol.route is not Route.PINNED:
            first = self.states[0]
            return Row(sol.method, route, cas, first.state.e_ref,
                       first.e2, *cells, sol.conv, note)
        e_method = (sol.ensemble if sol.ensemble is not None
                    else float(np.mean([s.state.e_ref for s in self.states])))
        return Row(sol.method, route, cas, e_method,
                   float(np.mean(self.e2)), *cells, sol.conv, note)


_PRICERS = {Route.FREE: price_pyscf, Route.PINNED: price_classes,
            Route.RADIAL: price_pyscf,
            "pyscf": price_pyscf, "classes": price_classes}


# -------------------------------------------------------- the birth certificate

def core_leak(space, states) -> float:
    """How far the solution's core block drifted off the active
    space's frozen core span: the S-norm of the component outside the
    span (0 for a space used as built).  The optimizer returns its
    core block off the frozen span at its convergence noise (observed
    1.1e-06 on carbon, with and without canonicalization)."""
    worst = 0.0
    for st in states:
        s = st.mf.get_ovlp()
        core = st.core
        d = core - space.core @ (space.core.T @ s @ core)
        worst = max(worst, float(np.sqrt(np.trace(d.T @ s @ d))))
    return worst

FOLDS = ("raw", "averaged")


def cas_hamiltonian(mol, mf, active, core, fold: str = "raw") -> tuple:
    """The active-space Hamiltonian: (h1, eri) in the given active
    columns with the core folded into h1 -- PySCF's own FCI feed.

    Parameters
    ----------
    fold : ``"raw"`` -- the core field as the SCF solved it (PySCF's
        CASSCF/CASCI convention; the free routes' solvers);
        ``"averaged"`` -- the core density's l = 0 component
        (``operators.active_space_integrals``'s default; the pinned
        solvers').  The two are the SAME Hamiltonian on a purified
        core (spherical by construction) and differ by the core's
        polarization energy on a raw one (observed on a frozen
        carbon ROHF core: 2.9e-05 Eh).
    """
    h1, _ = active_space_integrals(mol, mf, active, core.shape[1],
                                   spherical_core=(fold == "averaged"),
                                   c_core=core)
    return h1, ao2mo.kernel(mol, active)


def energy_expectation(mol, mf, active, core, sector, ci,
                       fold: str = "raw") -> float:
    """<<Psi|H|Psi>> in the given active block -- the CAS energy's
    convention.  For a state's own columns this is its ``e_cas``;
    on any other columns it is strictly higher (the variational
    principle is the detector of a foreign vector)."""
    h1, eri = cas_hamiltonian(mol, mf, active, core, fold)
    return float(fci.direct_spin1.energy(h1, eri, ci, active.shape[1], sector))


def assert_consistent(states, space=None, fold: str = "raw",
                      tol=EIGENPAIR_TOL) -> dict:
    """The birth certificate: refuse unless every state is a
    CONSISTENT object -- what NEVPT actually consumes.

    (1) its orbitals are S-orthonormal (``ORTHO_TOL``) and the CASCI
        object's partition (ncore, ncas, nelecas) is the active
        space's, when one is given;
    (2) its CI vector is stationary in ITS OWN orbitals: the energy
        expectation in the state's active block equals the stored CAS
        energy within ``tol``.

    Parameters
    ----------
    states : the solution's states.
    space : the :class:`~vv.windows.ActiveSpace` the routes ran on.
    fold : the core fold of the SOLVERS that produced the states
        (:func:`cas_hamiltonian`) -- each route passes its own.
    tol : the energy residual's band, Eh.

    Returns
    -------
    ``{"ortho": the worst orthonormality deviation, "residual": the
    worst energy residual}``.

    Raises
    ------
    ValueError : a state fails either clause; the message names the
        state and the reading.
    """
    ortho, residual, hamiltonians = 0.0, 0.0, {}
    for st in states:
        mo = st.mo_coeff
        if space is not None and (st.ncore, st.ncas, st.nelecas) != (
                space.ncore, space.ncas, tuple(space.sector)):
            raise ValueError(
                f"state {st.root}: its CASCI object's partition "
                f"({st.ncore}, {st.ncas}, {st.nelecas}) is not the "
                f"active space's ({space.ncore}, {space.ncas}, "
                f"{tuple(space.sector)})")
        s = st.mf.get_ovlp()
        dev = float(np.abs(mo.T @ s @ mo - np.eye(mo.shape[1])).max())
        ortho = max(ortho, dev)
        if dev > ORTHO_TOL:
            raise ValueError(
                f"state {st.root}: its orbitals are not S-orthonormal "
                f"(max|C^T S C - I| = {dev:.2e} > {ORTHO_TOL:g})")
        key = id(st.mc.mo_coeff)
        if key not in hamiltonians:
            hamiltonians[key] = cas_hamiltonian(st.mol, st.mf, st.active,
                                                st.core, fold)
        h1, eri = hamiltonians[key]
        e = float(fci.direct_spin1.energy(h1, eri, st.ci, st.ncas, st.nelecas))
        res = abs(e - st.e_cas)
        residual = max(residual, res)
        if res > tol:
            raise ValueError(
                f"state {st.root}: its CI vector is not stationary in "
                f"its own orbitals -- <Psi|H|Psi> misses the stored "
                f"CAS energy by {res:.2e} Eh (band {tol:g}): the "
                f"vector belongs to another orbital set")
    return {"ortho": ortho, "residual": residual}


def residual_norm(states, fold: str = "raw") -> float:
    """The worst eigenvector residual ``||(H - E) Psi||`` over the
    states (``Psi`` normalized; ``H`` the active-space Hamiltonian of
    :func:`cas_hamiltonian`, in the solvers' core fold) -- the birth
    certificate's second half.  ``<Psi|H|Psi> = E`` holds for a MIXTURE
    of two roots whose stored energy is its own expectation;
    ``||(H - E) Psi|| = 0`` only for an eigenvector.

    Matrix-free through PySCF's own contractions, in the kernel's
    convention (:func:`pyscf.fci.direct_spin1.energy`):
    ``contract_2e`` over the raw chemist tensor is ``2 V + G`` (the
    ordered products ``E_pq E_rs = E_pr,qs + delta_qr E_ps``), so
    ``H = h + V`` reads ``contract_1e(h - G/2) + contract_2e(eri) / 2``
    with ``G_ps = sum_q (pq|qs)`` -- its expectation is ``energy()``'s
    to roundoff; the naive sum of both contractions is off by
    ``V + G``.  Never a dense build."""
    worst, hamiltonians, one_body = 0.0, {}, {}
    for st in states:
        key = id(st.mc.mo_coeff)
        if key not in hamiltonians:
            hamiltonians[key] = cas_hamiltonian(
                st.mol, st.mf, st.active, st.core, fold)
        h1, eri = hamiltonians[key]
        if key not in one_body:
            e4 = ao2mo.restore(1, np.asarray(eri), st.ncas)
            one_body[key] = h1 - 0.5 * np.einsum("pqqs->ps", e4)
        ci = np.asarray(st.ci)
        d = fci.direct_spin1
        h_psi = (d.contract_1e(one_body[key], ci, st.ncas, st.nelecas)
                 + 0.5 * d.contract_2e(eri, ci, st.ncas, st.nelecas))
        r = h_psi - st.e_cas * ci
        worst = max(worst, float(np.linalg.norm(r) / np.linalg.norm(ci)))
    return worst


# ----------------------------------------------------------------- the births

def _born(route, method, space, states, conv, ensemble=None) -> Solution:
    # each route's states are certified in its own solvers' core fold
    fold = "averaged" if route is Route.PINNED else "raw"
    cert = assert_consistent(states, space, fold)
    cert["eigvec"] = residual_norm(states, fold)
    cert["core_leak"] = core_leak(space, states)
    return Solution(route, method, tuple(states), conv, ensemble, cert)


def _optimize(mf, space, budget, weights=None) -> tuple:
    """PySCF's CASSCF -- state-averaged over ``weights`` when given --
    run to its budget (``conv_tol`` stays PySCF's 1e-7).  Returns
    (mc, the conv cell): the cell's |dE| is the LAST callback's (the
    final macro-cycle end) and the count is the TRUE macro-cycle
    count (PySCF's ``imacro`` is 1-based and its callback fires per
    MICRO iteration AND per macro cycle)."""
    mc = mcscf.CASSCF(mf, space.ncas, space.sector)
    for k, val in budget.items():
        setattr(mc, k, val)
    mc.conv_tol = 1e-7
    trace = {"imacro": 0, "de": float("nan")}

    def _cb(envs):
        trace["de"] = abs(float(envs.get("de", float("nan"))))
        m = int(envs.get("imacro", 0))
        if m > trace["imacro"]:
            trace["imacro"] = m

    mc.callback = _cb
    if weights is not None:
        mc.state_average_(list(weights))
    mc.kernel(space.mo)
    return mc, conv_of(trace["de"], trace["imacro"], bool(mc.converged))


def _readout(mf, space, mo_coeff, nroots, ci0=None, exact=False,
             fcisolver=None):
    """PySCF's multi-root CASCI on the given orbitals -- the
    readout of an optimized state-averaged wavefunction
    (``examples/mrpt/41-for_state_average.py``), optionally seeded
    from the optimizer's own vectors.  ``canonicalization`` off: the
    window exactly as converged.

    ``exact`` -- an outright diagonalization instead of the Davidson:
    PySCF diagonalizes its P-space Hamiltonian when the P-space holds
    every determinant of the sector, so the solver's ``pspace_size``
    is set to the sector's dimension (no guess, no missed root), and
    its dense eigensolver is numpy's (:func:`_dense_eigh`).

    ``fcisolver`` -- a ready solver object replacing CASCI's own (the
    held route's penalized one; default: PySCF's)."""
    cas = mcscf.CASCI(mf, space.ncas, space.sector)
    cas.mo_coeff = mo_coeff
    cas.canonicalization = False
    if fcisolver is not None:
        cas.fcisolver = fcisolver
    cas.fcisolver.nroots = nroots
    if exact:
        dim = sector_dimension(space.ncas, *space.sector)
        _dense_fits(dim)
        cas.fcisolver.pspace_size = dim
        cas.fcisolver.eig = _dense_eigh
    cas.kernel(ci0=ci0)
    return cas


def _available_bytes() -> int:
    """The memory the box can hand out now (0 where it cannot be read)."""
    try:
        return os.sysconf("SC_AVPHYS_PAGES") * os.sysconf("SC_PAGE_SIZE")
    except (ValueError, OSError, AttributeError):
        return 0


def _dense_fits(dim: int) -> float:
    """The GiB an exact readout of ``dim`` determinants needs -- the
    dense Hamiltonian and LAPACK's divide-and-conquer workspace, three
    matrices of ``dim^2`` doubles.

    Raises
    ------
    ValueError : it would take more than ``DENSE_SHARE`` of the
        available memory (the Davidson readout is the alternative).
    """
    need = 3 * dim * dim * 8
    have = _available_bytes()
    if have and need > DENSE_SHARE * have:
        raise ValueError(
            f"the exact readout of {dim} determinants needs "
            f"{need / 2**30:.1f} GiB, more than {DENSE_SHARE:g} of the "
            f"{have / 2**30:.0f} GiB available -- a Davidson readout, or "
            f"a bigger box")
    return need / 2**30


def _dense_eigh(op, x0=None, precond=None, **kwargs):
    """The dense eigensolver of an exact readout: numpy's ``eigh``
    (LAPACK's divide-and-conquer driver).  PySCF's solver hands the
    P-space Hamiltonian to ``scipy.linalg.eigh``, whose default driver
    measured unfinished after 40 min on 16731 determinants where
    numpy's takes 32 s (32 threads); a callable operator keeps
    PySCF's Davidson."""
    return np.linalg.eigh(op)


def _certify_free(sub, space) -> None:
    """The free and the radial routes' substrate is the C1 reference.
    On a symmetry-tagged molecule PySCF hands a plain CASCI/CASSCF its
    symmetry-adapted classes, and the FCI is pinned to one irrep --
    a different calculation (observed 2e-02 Eh above the sector
    ground on one window); the symmetry-tagged substrate belongs to
    the pinned routes.

    Raises
    ------
    ValueError : the substrate's molecule is symmetry-tagged; or the
        active space fails its certificate.
    """
    if getattr(sub.mol, "symmetry", False):
        raise ValueError(
            "a free route on a symmetry-tagged substrate: PySCF pins "
            "the FCI to one irrep there (a different calculation) -- "
            "the free routes run on the C1 reference")
    space.certify(sub.mf)


def free_casci(sub, space) -> Solution:
    """The free route at the CI level: PySCF's CASCI in the window as
    built -- the frozen pricing class (what the perturbation sees
    before any relaxation)."""
    _certify_free(sub, space)
    cas = mcscf.CASCI(sub.mf, space.ncas, space.sector)
    cas.canonicalization = False
    cas.kernel(space.mo)
    conv = conv_of(cas.fcisolver.conv_tol, None)   # a CI solve: the requested tolerance
    return _born(Route.FREE, "casci", space, [State(cas, 0)], conv)


def free_casscf(sub, space, budget=BUDGET) -> Solution:
    """The free route, single root: PySCF's plain CASSCF from the
    window, then the readout of its lowest root in the converged
    orbitals."""
    _certify_free(sub, space)
    mc, conv = _optimize(sub.mf, space, budget)
    cas = _readout(sub.mf, space, mc.mo_coeff, nroots=1)
    return _born(Route.FREE, "casscf", space, [State(cas, 0)], conv)


def _column_ls(mol, s, cols) -> list[int]:
    """The angular momentum of each active column -- the parity
    meter's input.

    Raises
    ------
    ValueError : a column lies outside one (l, m) sector (a block
        with a mixed column has no sharp parity to read).
    """
    labels = lm_labels(mol, s, cols)
    mixed = [k for k, lab in enumerate(labels) if lab is None]
    if mixed:
        raise ValueError(
            f"active column(s) {mixed} lie outside one (l, m) sector: "
            f"the parity meter reads l-pure blocks only")
    return [lab[0] for lab in labels]


def _cold(sub, space, mo, nroots, parity=False) -> tuple[list, list]:
    """A cold multi-root readout of ``min(nroots, the sector's
    dimension)`` roots in the window whose [core | active] is
    ``mo``'s: (the roots as uncategorized states, their (<L^2>,
    <S^2>[, parity])) -- the seeds' and the trap check's instrument.
    Exact up to ``FULL_DIM`` determinants (the module docstring's first
    warning).  ``parity`` appends each root's parity (a three-key
    term's reads)."""
    dim = sector_dimension(space.ncas, *space.sector)
    nroots = min(nroots, dim)
    mo = orthonormalize(mo, sub.mf.get_ovlp(), space.ncore, space.ncas)
    win = ActiveSpace(mo, space.ncore, space.ncas, space.sector)
    cas = _readout(sub.mf, win, mo, nroots, exact=dim <= FULL_DIM)
    states = [State(cas, k) for k in range(nroots)]
    m = Meters(sub.mol, win.active, win.sector,
               ls=_column_ls(sub.mol, sub.mf.get_ovlp(), win.active)
               if parity else None)
    if not parity:
        return states, [m.of(st.ci) for st in states]
    return states, [m.of(st.ci) + (m.parity(st.ci),) for st in states]


def _dev(meter, term) -> float:
    """One root's distance from the term's key: the largest gap over
    the key's components ((<L^2>, <S^2>) or with the parity)."""
    return max(abs(a - b) for a, b in zip(meter, term))


def term_levels(states, meters, term, nroots) -> list:
    """The solved roots that carry the term, clustered into LEVELS:
    every root within ``SEED_DEV`` of the term's key,
    ordered by energy and cut wherever neighbours lie farther apart
    than ``LEVEL_TOL``.  Each entry is one level's root indices; a
    COMPLETE level counts ``nroots`` (a shorter one is cut by the
    solve's depth, or not one degenerate term).

    Two configurations of one term read the same (<L^2>, <S^2>) and
    make two levels, told apart by their energies.
    """
    hit = sorted((k for k, meter in enumerate(meters)
                  if _dev(meter, term) <= SEED_DEV),
                 key=lambda k: states[k].e_ref)
    levels, cluster = [], []
    for k in hit:
        if cluster and (states[k].e_ref
                        - states[cluster[-1]].e_ref) * 1e3 > LEVEL_TOL:
            levels.append(cluster)
            cluster = []
        cluster.append(k)
    if cluster:
        levels.append(cluster)
    return levels


def _term_spectrum(sub, space, mo, term, nroots, count, margin=SEED_MARGIN):
    """A cold solve deep enough to hold ``count`` complete levels of
    the term (:func:`term_levels`), from ``nroots + margin`` roots up
    to the whole sector.  Returns (the states, their meters, the
    term's levels as :func:`term_levels` clusters them)."""
    dim = sector_dimension(space.ncas, *space.sector)
    want = min(nroots + margin, dim)
    parity = len(term) == 3
    while True:
        states, meters = _cold(sub, space, mo, want, parity=parity)
        levels = term_levels(states, meters, term, nroots)
        if (sum(len(c) == nroots for c in levels) >= count
                or len(states) >= dim):
            return states, meters, levels
        want = min(2 * want, dim)


def term_seed(sub, space, term, nroots, margin=SEED_MARGIN, level=0) -> list:
    """The term's components in the window as built, from a cold
    solve: the ``level``-th complete level of the term from below (0:
    its lowest) -- the starting vectors of a state average that must
    describe that level.  The solve deepens (up to the whole sector)
    until the level is complete.

    Parameters
    ----------
    term : the key every component carries -- (L(L+1), S(S+1)) or
        with the parity as a third component.
    nroots : the term's components in this sector (its M_L set).
    level : which level of the term, from below.
    margin : the extra roots of the first solve beside the term.

    Raises
    ------
    ValueError : the window holds fewer than ``level + 1`` complete
        levels of the term.
    """
    states, meters, levels = _term_spectrum(
        sub, space, space.mo, term, nroots, level + 1, margin)
    complete = [c for c in levels if len(c) == nroots]
    if len(complete) <= level:
        raise ValueError(
            f"the frozen window holds {len(complete)} complete level(s) "
            f"of the term ({sum(len(c) for c in levels)} of its roots carry "
            f"it) among its lowest {len(states)} roots; the seed needs its "
            f"level no. {level} (<L^2> {[round(x[0], 4) for x in meters]})")
    return [states[k].ci for k in complete[level]]


def _cold_enough(sub, space, mo, term, nroots, tracked, strict, spin):
    """The fresh solve the trap check reads, deepened until it holds
    what the check needs: under ``strict`` the window's lowest roots;
    an excited term: every root up to the tracked energy; a held
    spin: ``nroots`` roots of that spin.  Exact up to ``FULL_DIM``
    determinants (there the whole sector is one dense
    diagonalization, so depth is free).  Returns (the states, their
    meters).

    Raises
    ------
    ValueError : the fresh solve of the whole sector does not reach
        the tracked energy (an excited term); or the sector holds
        fewer than ``nroots`` roots of the held spin.
    """
    parity = len(term) == 3
    dim = sector_dimension(space.ncas, *space.sector)
    ss = None if spin is None else spin * (spin + 1)
    want = nroots + SEED_MARGIN

    def enough(states, meters):
        if not strict and states[-1].e_ref < tracked and len(states) < dim:
            return False
        if ss is None or len(states) >= dim:
            return True
        return sum(abs(m[1] - ss) <= SEED_DEV for m in meters) >= nroots

    states, meters = _cold(sub, space, mo, want, parity=parity)
    while not enough(states, meters):
        want = min(2 * want, dim)
        states, meters = _cold(sub, space, mo, want, parity=parity)
    if not strict and states[-1].e_ref < tracked:
        raise ValueError(
            "the fresh solve of the whole sector ("
            f"{len(states)} roots) does not reach the tracked ensemble "
            f"energy {tracked:.8f} Eh")
    if ss is not None and sum(abs(m[1] - ss) <= SEED_DEV
                              for m in meters) < nroots:
        raise ValueError(
            f"the sector holds fewer than {nroots} roots of spin "
            f"{spin} (S^2 = {ss:g}) among its {len(states)} roots")
    return states, meters


def _trap(states, meters, term, nroots, tracked, strict, spin) -> dict:
    """The TRAP CHECK on a fresh solve (:func:`_cold_enough`): the
    tracked roots must be ONE complete level of the term -- ``nroots``
    degenerate roots -- lying at the tracked energy (``TRAP_TOL``).
    ``strict``: that level is the window's LOWEST -- of the term's own
    spin where one is held, of the whole window otherwise; any clause
    failing refuses.  Otherwise the term's roots within ``NEAR_TOL``
    of the tracked energy are the picture, and the index of the
    complete level carrying it is reported (None when the tracked
    roots are not one: a split or a mixed level -- disclosed, never
    refused).  The seed's level is where the tracking starts; the
    converged window's is where it ends.

    Returns
    -------
    ``{"below", "above", "which", "picture"}`` -- the gaps in mEh from
    the tracked roots to the nearest other root below and above (NaN
    where the solve holds none; all NaN and an empty picture when no
    root of the term lies at the tracked energy), ``which`` (0 under
    ``strict``), the picture as ``((dE mEh, <L^2>, <S^2>) per root,
    lowest first)`` -- and ``"foreign_below"``: ``(count, gap mEh)``
    of the roots of ANOTHER spin under the tracked level (None
    without a held spin).

    Raises
    ------
    ValueError : under ``strict`` a clause fails (the message names the
        reading).
    """
    if strict:
        if spin is None:
            chosen = list(range(nroots))
        else:
            ss = spin * (spin + 1)
            chosen = [k for k, m in enumerate(meters)
                      if abs(m[1] - ss) <= SEED_DEV][:nroots]
        e = [states[k].e_ref for k in chosen]
        spread = (max(e) - min(e)) * 1e3
        dev = max(_dev(meters[k], term) for k in chosen)
        whose = f"lowest {nroots}" if spin is None else \
            f"lowest {nroots} of spin {spin}"
        if (spread > LEVEL_TOL or dev > SEED_DEV
                or abs(float(np.mean(e)) - tracked) > TRAP_TOL):
            raise ValueError(
                "the state average's tracked roots are not the converged "
                f"window's {whose}: a fresh solve reads a lowest "
                f"level of spread {spread:.4f} mEh (band {LEVEL_TOL:g}) at "
                f"max term deviation {dev:.1e} (band {SEED_DEV:g}), "
                f"{float(np.mean(e)) - tracked:+.2e} Eh from the tracked "
                f"ensemble (band {TRAP_TOL:g})")
        which, picture = 0, ()
    else:
        chosen = [k for k, meter in enumerate(meters)
                  if _dev(meter, term) <= SEED_DEV
                  and abs(states[k].e_ref - tracked) * 1e3 <= NEAR_TOL]
        picture = tuple(sorted(
            ((states[k].e_ref - tracked) * 1e3, meters[k][0], meters[k][1])
            for k in chosen))
        complete = [c for c in term_levels(states, meters, term, nroots)
                    if len(c) == nroots]
        hit = [j for j, c in enumerate(complete)
               if abs(float(np.mean([states[k].e_ref for k in c]))
                      - tracked) <= TRAP_TOL]
        which = hit[0] if hit else None
    if not chosen:            # an energy no root of the term carries
        return {"below": float("nan"), "above": float("nan"),
                "which": None, "picture": (), "foreign_below": None}
    e = [states[k].e_ref for k in chosen]
    others = [(k, st.e_ref) for k, st in enumerate(states) if k not in chosen]
    ss = None if spin is None else spin * (spin + 1)
    own_spin = [k for k, _x in others
                if ss is None or abs(meters[k][1] - ss) <= SEED_DEV]
    # BELOW counts the term's own spin where one is held; the other
    # spins under the level are the foreign reading
    lower = [x for k, x in others if x < min(e) and k in own_spin]
    higher = [x for _k, x in others if x > max(e)]
    foreign = None
    if spin is not None:
        other = [x for k, x in others if x < min(e) and k not in own_spin]
        foreign = (len(other),
                   (min(e) - max(other)) * 1e3 if other else float("nan"))
    return {"below": (min(e) - max(lower)) * 1e3 if lower else float("nan"),
            "above": (min(higher) - max(e)) * 1e3 if higher else float("nan"),
            "which": which, "picture": picture, "foreign_below": foreign}


def _tracked_level(sub, space, mo, term, nroots, tracked, strict=True) -> tuple:
    """The TRAP CHECK of a state average without a held spin, in its
    four-reading form: a fresh, wider cold solve of the window whose
    [core | active] is ``mo``'s (:func:`_cold_enough`), checked by
    :func:`_trap`.

    Returns
    -------
    ``(below, above, which, picture)`` -- under ``strict`` ``(NaN, the
    gap above the level, 0, ())``; otherwise the picture as
    ``((dE mEh, <L^2>, <S^2>) per root, lowest first)``, ``which`` as
    :func:`_trap` gives it, and the gaps in mEh from the picture's
    roots to the nearest other root below and above them (NaN where
    the solve holds none; all NaN and an empty picture when no root of
    the term lies at the tracked energy).
    """
    states, meters = _cold_enough(sub, space, mo, term, nroots, tracked,
                                  strict, None)
    t = _trap(states, meters, term, nroots, tracked, strict, None)
    return t["below"], t["above"], t["which"], t["picture"]


# ------------------------------------------------------------- the spin hold

def held_solver(mol, sector, spin, shift=SPIN_SHIFT):
    """PySCF's spin-penalized FCI solver holding the spin ``S = spin``
    in the sector: ``H + shift * (S^2 - S(S+1))`` in its LINEAR form,
    the one PySCF takes when ``S(S+1) < Ms(Ms+1) + 0.1`` -- every
    other spin of the sector then sits ABOVE the target (``S = Ms``,
    the sector's lowest spin; the sector's higher spins go up by
    ``shift * (S'(S'+1) - S(S+1))``).

    Returns
    -------
    A solver object (Davidson-only, by PySCF's design) whose
    ``contract_2e`` carries the penalty.

    Raises
    ------
    ValueError : ``spin`` is not the sector's lowest spin -- a lower
        one would be pushed DOWN.
    """
    sz = abs(sector[0] - sector[1]) / 2
    if abs(spin - sz) > 1e-12:
        raise ValueError(
            f"spin = {spin} is not the sector's lowest spin (Ms = {sz:g}): "
            f"the linear penalty pushes a LOWER spin down -- the hold is "
            f"declared for S = Ms only")
    return fci.addons.fix_spin(fci.direct_spin1.FCISolver(mol), shift,
                               spin * (spin + 1))


def _tied_rotator(mol, s, ncore, ncas, labels):
    """PySCF's per-macro-cycle orbital rotation, followed by the tie of
    every l shell's radial over its m partners
    (:func:`vv.windows.tie_radials`): the ``tie=True`` optimizer walks
    the m-tied manifold only -- the rotation a complete term's ensemble
    keeps by its own invariance, held by construction."""
    a, b = ncore, ncore + ncas

    def rotate(mo, u, log=None):
        out = np.array(np.asarray(mo) @ np.asarray(u))
        out[:, a:b], _dev = tie_radials(mol, s, out[:, a:b],
                                        labels[a:b])
        # the tied columns sit in their (l, m) sectors: orthogonal to the
        # core and to each other; only the virtual block, which shared
        # their l subspaces, is re-orthonormalized on them
        head, virt = out[:, :b], out[:, b:]
        if virt.shape[1]:
            for _ in range(2):
                virt = virt - head @ (head.T @ s @ virt)
            out[:, b:] = lowdin(virt, s)
        return out

    return rotate


def _anisotropy(sub, mo, space) -> float | None:
    """How far the active block of ``mo`` lies from the m-tied form
    (:func:`vv.windows.tie_radials`): the block's columns must each sit
    in one (l, m) sector (a constrained solution's canonical active
    block does; its CORE block comes back in another gauge, m-mixed,
    so no lm-pure rebuild of the window is attempted here -- the
    restart idiom handles that).  None where the meter cannot read the
    block: a column outside one sector, or several radials per l."""
    mol, mf = sub.mol, sub.mf
    act = np.asarray(mo)[:, space.ncore:space.ncore + space.ncas]
    try:
        return tie_radials(mol, mf.get_ovlp(), act,
                           lm_labels(mol, mf.get_ovlp(), act))[1]
    except ValueError:
        return None


def _plain_twin(cas) -> object:
    """A PLAIN CASCI object carrying a held readout's own vectors and
    energies -- the object the states are born from and NEVPT prices.
    The energies are the plain ones (the penalty is 0 on an S-pure
    root); the birth certificate re-derives them from the plain
    Hamiltonian."""
    plain = mcscf.CASCI(cas._scf, cas.ncas, cas.nelecas)
    plain.mo_coeff = cas.mo_coeff
    plain.canonicalization = False
    plain.fcisolver.nroots = int(np.atleast_1d(np.asarray(cas.e_cas)).size)
    plain.ci = cas.ci
    plain.e_cas = cas.e_cas
    plain.e_tot = cas.e_tot
    plain.converged = cas.converged
    return plain


# ------------------------------------------------------------------ the routes

def radial_sa(sub, space, term, nroots, budget=BUDGET, level=0,
              strict=True, spin=None, tie=False) -> Solution:
    """The state average CONSTRAINED to the window's composition (the
    module docstring's radial route), the spin-held form included
    (``spin``): the production driver on the lm-pure sector basis
    under the radial mask, seeded with the term's components, its
    readout seeded from the optimizer's own vectors.

    Parameters
    ----------
    term : the key every root carries -- (L(L+1), S(S+1)) or, where
        configurations of one term share those, with the parity as a
        third component.
    nroots : the term's components in this sector (its M_L set).
    level : which level of the term seeds the tracking, from below (0:
        its lowest) -- where the tracking starts, not where it ends.
    strict : the tracked level must be the window's lowest -- the
        ground-term tracking (False: an excited term; the states
        below it are disclosed, and the level the tracking ends on is
        reported).  With ``spin``: lowest among the roots of that
        spin.
    spin : the term's spin S, held against the sector's other spins
        (THE HELD ROUTE, the module docstring; default None: the plain
        solver, the window's lowest roots).
    tie : after every macro cycle each l shell's radial is tied over
        its m partners (:func:`_tied_rotator`) -- the radial
        parameterization with ONE rotation per l instead of one per
        (l, m); needs exactly one radial per l (default False: PySCF's
        per-(l, m) rotations under the radial mask, which a complete
        term's ensemble ties by its own invariance).

    Returns
    -------
    The solution (``Route.RADIAL``); its certificate carries the
    birth readings; ``level_gap`` (the gap above the tracked level)
    and ``level_below`` (the gap below it; NaN where the fresh solve
    holds no root there -- always so under ``strict`` without a held
    spin); ``level_tracked`` (the tracked level's index among the
    term's complete levels in the converged window, 0 under
    ``strict``; None when the tracked roots are not one complete
    level there) and ``level_picture`` (the term's roots of the fresh
    solve around the tracked energy, as :func:`_trap` returns them;
    empty under ``strict``) -- all from :func:`_trap`` -- and
    ``closure`` (the converged window's largest closure meter); with
    ``spin``: ``spin`` and ``foreign_below`` ((count, gap mEh) of the
    other-spin roots under the tracked level); with a three-key term:
    ``parity`` ((min, max) over the tracked roots) and ``seed_parity``
    (False: the start window was not l-pure, so the seed read the
    term's two-key level); with ``spin``: ``purity`` ((max var L^2,
    max var S^2) over the tracked roots); ``anisotropy`` (the converged
    active block's distance from the m-tied radial form; None where a
    shell carries several radials per l).

    Raises
    ------
    ValueError : the term's key disagrees with the spin, or the hold
        is asked for a spin that is not the sector's lowest; the
        window is not lm-pure; the seed is refused; or the trap check
        (:func:`_trap`) fails -- in a fresh solve of the converged
        window the tracked roots are not one degenerate level of the
        term at the tracked energy (under ``strict``: not its lowest
        ``nroots``).
    """
    parity = len(term) == 3
    _certify_free(sub, space)
    if spin is not None:
        ss = spin * (spin + 1)
        if abs(term[1] - ss) > SEED_DEV:
            raise ValueError(
                f"spin = {spin} holds S(S+1) = {ss:g}; the term's key "
                f"reads {term[1]:g}")
        if abs((space.sector[0] - space.sector[1]) / 2 - spin) > 1e-12:
            raise ValueError(
                f"spin = {spin} is not the sector's lowest spin: the hold "
                f"is declared for S = Ms only (vv.routes.held_solver)")
    mol, mf = sub.mol, sub.mf
    mo, labels = lm_basis(sub, space)
    mask = mask_radial_rotations(labels, space.ncore, space.ncas)
    # the parity key seeds only where the start window is l-pure: a
    # free optimizer's residual block has no sharp parity to read, and
    # there the term's two-key level seeds (disclosed)
    l_pure = parity and all(
        lab is not None for lab in lm_labels(
            mol, mf.get_ovlp(), space.active, pure=1.0 - SEED_DEV))
    seed = term_seed(sub, space, term if l_pure else term[:2], nroots,
                     level=level)
    mc_opts = {**budget, "ci": seed}
    readout_solver = None
    if spin is not None:
        # two instances: the optimizer's and the readout's own
        mc_opts["fcisolver"] = held_solver(mol, space.sector, spin)
        readout_solver = held_solver(mol, space.sector, spin)
    if tie:
        mc_opts["rotate_mo"] = _tied_rotator(mol, mf.get_ovlp(),
                                             space.ncore, space.ncas, labels)
    out = constrained_casscf(mf, space.ncas, space.sector, None, mo_full=mo,
                             mask=mask, weights=[1.0 / nroots] * nroots,
                             mc_opts=mc_opts)
    mo_out = np.asarray(out.mo_coeff)
    cas = _readout(mf, space, mo_out, nroots, ci0=list(out.ci),
                   fcisolver=readout_solver)
    if spin is not None:
        cas = _plain_twin(cas)      # the states are born PLAIN
    conv = conv_of(out.conv_dE, out.cycles, bool(out.mc.converged))
    sol = replace(_born(Route.RADIAL, "sa-casscf", space,
                        [State(cas, k) for k in range(nroots)], conv),
                  ensemble=float(out.mc.e_tot))
    tracked = float(np.mean([st.e_ref for st in sol.states]))
    states, meters = _cold_enough(sub, space, mo_out, term, nroots, tracked,
                                  strict, spin)
    t = _trap(states, meters, term, nroots, tracked, strict, spin)
    sol.certificate["level_gap"] = t["above"]
    sol.certificate["level_below"] = t["below"]
    sol.certificate["level_tracked"] = t["which"]
    sol.certificate["level_picture"] = t["picture"]
    if spin is not None:
        sol.certificate["spin"] = spin
        sol.certificate["foreign_below"] = t["foreign_below"]
    if parity:
        sol.certificate["seed_parity"] = bool(l_pure)
    sol.certificate["closure"] = max(window_closure(
        mol, sol.states[0].active).values())
    sol.certificate["anisotropy"] = _anisotropy(sub, mo_out, space)
    if parity or spin is not None:
        m = Meters(mol, sol.states[0].active, sol.states[0].nelecas,
                   ls=_column_ls(mol, mf.get_ovlp(), sol.states[0].active))
        if parity:
            p = [m.parity(st.ci) for st in sol.states]
            sol.certificate["parity"] = (min(p), max(p))
        if spin is not None:
            v = [m.purity(st.ci) for st in sol.states]
            sol.certificate["purity"] = (max(a for a, _b in v),
                                         max(b for _a, b in v))
    return sol


def free_sa(sub, space, nroots, budget=BUDGET) -> Solution:
    """The free route, state-averaged: PySCF's state average over the
    ``nroots`` lowest roots (uniform weights), then the multi-root
    readout in the converged orbitals, seeded from the optimizer's
    own vectors (unseeded, the davidson tails mix a quasi-degenerate
    block at the 1e-5 level)."""
    _certify_free(sub, space)
    mc, conv = _optimize(sub.mf, space, budget,
                         weights=[1.0 / nroots] * nroots)
    nsa = cistring.num_strings(space.ncas, space.sector[0])
    nsb = cistring.num_strings(space.ncas, space.sector[1])
    ci0 = [np.asarray(c).ravel().reshape(nsa, nsb) for c in mc.ci]
    cas = _readout(sub.mf, space, mc.mo_coeff, nroots, ci0)
    sol = _born(Route.FREE, "sa-casscf", space,
                [State(cas, k) for k in range(nroots)], conv)
    return replace(sol, ensemble=float(mc.e_tot))


def pinned_casci(sub, space, term, conv_tol: float = 1e-12) -> Solution:
    """The pinned route at the CI level: one block solve per D2h
    component of the term, in the window as built (the production
    runner ``run_irrep_casci`` -- marked: under test).

    Parameters
    ----------
    term : (L, parity) the target term (``parity`` is the
        configuration's total inversion parity).
    conv_tol : the pinned solvers' CI tolerance.
    """
    space.certify(sub.mf)
    roots = run_irrep_casci(*sub.d2h, space.active, space.ncore,
                            *space.sector, *term, conv_tol=conv_tol,
                            c_core=space.core)
    states = _pinned_states(sub, space, space.mo, term, roots, conv_tol)
    return _born(Route.PINNED, "casci", space, states,
                 conv_of(conv_tol, None))


def pinned_sa(sub, space, term, budget=BUDGET, conv_tol: float = 1e-12) -> Solution:
    """The pinned route, state-averaged: the component ensemble
    optimized (the production runner ``run_irrep_sa`` -- marked: under
    test), then the exact per-component roots re-solved in the
    CONVERGED window ON THE ORBITALS AS RETURNED -- the readout of
    PySCF's own recommendation for a state-averaged wavefunction
    (``examples/mrpt/41-for_state_average.py``).  The states are born
    from that readout: the optimizer's orbitals with their own core
    block, never the start window's.

    Notes
    -----
    The optimizer returns its core block off the frozen span at its
    convergence noise, and ``run_irrep_sa``'s internal readout folds
    the FROZEN core while using the returned active block -- a
    consistent-to-1e-6 object (:func:`core_leak`).  The states here
    are consistent exactly: their readout folds the returned core
    block.  The shift between the two readouts is the certificate's
    ``readout_shift`` reading; ``ortho_in`` is the deviation of the
    optimizer's orbitals as returned; ``ensemble_dev`` is the distance
    from the readout's component mean to the optimizer's ensemble
    energy (the two readouts describe one solution).
    """
    space.certify(sub.mf)
    mol, mf = sub.d2h
    out = run_irrep_sa(mol, mf, space.active, space.ncore,
                       *space.sector, *term, conv_tol=conv_tol,
                       c_core=space.core, mc_opts=budget)
    # the optimizer's orbitals, made exactly S-orthonormal block by
    # block (its symmetry-adapted optimizer returns the virtual block
    # orthonormal only to ~4e-05; the C1 one: 5e-12)
    returned = np.asarray(out["mo"])
    ortho_in = float(np.abs(returned.T @ mf.get_ovlp() @ returned
                            - np.eye(returned.shape[1])).max())
    mo = orthonormalize(returned, mf.get_ovlp(), space.ncore, space.ncas)
    active = slice(space.ncore, space.ncore + space.ncas)
    roots = run_irrep_casci(mol, mf, mo[:, active], space.ncore,
                            *space.sector, *term, conv_tol=conv_tol,
                            c_core=mo[:, :space.ncore])
    conv = conv_of(out["conv_dE"], out["cycles"], bool(out["converged"]))
    states = _pinned_states(sub, space, mo, term, roots, conv_tol)
    sol = _born(Route.PINNED, "sa-casscf", space, states, conv)
    sol.certificate["ortho_in"] = ortho_in
    # the readout's component mean against the optimizer's own ensemble
    sol.certificate["ensemble_dev"] = abs(float(np.mean(
        [s.e_ref for s in states])) - float(out["e_tot"]))
    sol.certificate["readout_shift"] = max(
        float(np.max(np.abs(np.asarray(e) - np.asarray(out["roots"][irrep][0]))))
        for irrep, (e, _ci) in roots.items())
    return replace(sol, ensemble=float(out["e_tot"]))


def _pinned_states(sub, space, mo, term, roots, conv_tol) -> list:
    """The states of a pinned readout: per component block a
    kernel-ready CASCI object on the ONE MO matrix the block's roots
    were solved in (``mo``), carrying the block's own solver (mrpt's
    canonicalization then stays in the block) and the closed-core
    bookkeeping in ``e_tot``."""
    mol, mf = sub.d2h
    mo = np.asarray(mo, dtype=float)
    orbsyms = orb_irreps(mol, mo[:, space.ncore:space.ncore + space.ncas])
    # the core bookkeeping of the core the readout folded: the states'
    # own core block
    core_part = closed_shell_core_energy(mf, mo[:, :space.ncore])
    states = []
    for irrep, solver, mult in irrep_solvers(mol, orbsyms, *term, conv_tol):
        e_arr, ci = roots[irrep]
        e_arr = np.atleast_1d(np.asarray(e_arr, dtype=float))
        mc = mcscf.CASCI(mf, space.ncas, space.sector)
        mc.mo_coeff = mo
        mc.fcisolver = solver
        mc.orbsym = orbsyms
        mc.fcisolver.orbsym = np.asarray(orbsyms)
        # PySCF's native form: a single-root object holds the bare
        # (nsa, nsb) vector (mrpt's load_ci returns mc.ci as it is
        # when nroots == 1), a multi-root one a list of them
        ci_arr = np.asarray(ci)
        mc.ci = (ci_arr[0] if ci_arr.ndim == 3 else ci_arr) if mult == 1 \
            else [np.asarray(x) for x in ci_arr]
        mc.e_cas = e_arr[:mult]
        mc.e_tot = float(mc.e_cas[0] + core_part)
        states += [State(mc, k, irrep) for k in range(mult)]
    return states


__all__ = ["BUDGET", "DENSE_SHARE", "LEVEL_TOL", "Priced", "PricedState",
           "SEED_DEV", "SPIN_SHIFT", "Solution",
           "State", "assert_consistent", "cas_hamiltonian",
           "energy_expectation", "free_casci", "free_casscf", "free_sa",
           "held_solver", "pinned_casci", "pinned_sa", "radial_sa",
           "residual_norm", "term_levels", "term_seed"]
