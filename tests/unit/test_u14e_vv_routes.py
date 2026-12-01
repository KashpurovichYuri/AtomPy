"""The routes of the V&V library (scripts/u14e/vv/routes.py) on the
frozen carbon reference's 2p^2 window: every solution is a certified
object (its orbitals orthonormal, its CI stationary in ITS OWN
orbitals, in its solvers' core fold), the inconsistent pair that
mispriced six table rows cannot pass the certificate, the free and
the pinned routes agree on the frozen window and on the state average,
the two pricing adapters agree, the Hamiltonian of the certificate
matches the determinant-basis construction, and the row conventions
follow the route.  The RADIAL route -- the state average constrained
to the window's composition -- lands the free ensemble on a closed
window in an exactly closed window of its own, keeps a channel's
composition, and its seed and its trap check refuse what they should;
a term's levels are told apart by energy, the seed deepens until its
level is complete, and the excited form tracks a term's higher level
and discloses its neighbours (no SCF; tests/carbon_reference.py)."""

import copy

import numpy as np
import pytest
import scipy.linalg
from pyscf import fci

from atomterm.operators import build_operators
from atomterm.operators import ci_in_detbasis_order, parity_operator
from atomterm.windows import lowdin, shell_weights

from vv import cases as ladder
from vv.channels import Channel, channel_block, virtual_spectrum
from vv.meters import Meters
from vv.pricing import price_classes, price_pyscf
from vv.routes import (SPIN_SHIFT, State, assert_consistent,
                       energy_expectation, free_casci, free_casscf, free_sa,
                       held_solver, pinned_casci, pinned_sa, radial_sa,
                       term_levels, term_seed)
from vv.table import Route
from vv.windows import window_from_shells, window_with_channels

import vv.routes as routes

pytestmark = pytest.mark.fast

TERM = (1, "g")        # the 3P term of the 2p^2 window
SECTOR = (2, 0)
SHELLS = (("2p", 3),)


@pytest.fixture(scope="module")
def space(vv_substrate):
    """The 2p window on the purified core."""
    return ladder.visible_window(vv_substrate, SHELLS, SECTOR).space


@pytest.fixture(scope="module")
def frozen(space, vv_substrate):
    """(the free frozen solution priced, the pinned one priced)."""
    return (free_casci(vv_substrate, space).price(),
            pinned_casci(vv_substrate, space, TERM).price())


# ------------------------------------------------------ the birth certificate

def test_every_state_is_stationary_in_its_own_orbitals(frozen, space):
    for priced in frozen:
        cert = priced.solution.certificate
        assert cert["ortho"] < 1e-13
        assert cert["residual"] < 1e-12
        # re-certified by hand, in each route's own core fold
        fold = "raw" if priced.solution.route is Route.FREE else "averaged"
        again = assert_consistent([p.state for p in priced.states], space, fold)
        assert again["residual"] < 1e-12


def test_energy_expectation_matches_the_determinant_basis_hamiltonian(
        frozen, space, vv_substrate):
    # an independent construction of the same Hamiltonian: the
    # determinant-basis H (Slater-Condon over explicit determinants)
    # through the CI-order bridge, against the FCI feed of the
    # certificate -- both folding the SAME core columns (left to its
    # default, build_operators folds the canonical core, a different
    # Hamiltonian by 6e-07 Eh here)
    st = frozen[0].states[0].state
    parts = build_operators(vv_substrate.mol, vv_substrate.mf, st.active,
                            st.ncore, *SECTOR, c_core=st.core)
    w = ci_in_detbasis_order(st.ci.ravel(), st.ncas, *SECTOR)
    e_det = float(np.real(w @ parts["H"] @ w))
    e_fci = energy_expectation(st.mol, st.mf, st.active, st.core, SECTOR,
                               st.ci, fold="averaged")
    assert abs(e_det - e_fci) < 1e-10
    assert abs(e_fci - st.e_cas) < 1e-12


def test_each_route_is_certified_in_its_solvers_core_fold(vv_substrate):
    # the CANONICAL carbon core is polarized by the open shell (s/d_z^2
    # mixing): PySCF's fold (raw) and the pinned solvers' fold (the
    # spherical average) then differ by the polarization energy
    # (observed 2.9e-05 Eh) -- each route passes in its own fold only
    core = np.asarray(vv_substrate.mf.mo_coeff)[:, :2]
    raw = window_from_shells(vv_substrate.mol, vv_substrate.mf, SHELLS,
                             core, SECTOR).space
    free = free_casci(vv_substrate, raw)
    pinned = pinned_casci(vv_substrate, raw, TERM)
    for sol, own, other in ((free, "raw", "averaged"),
                            (pinned, "averaged", "raw")):
        states = [s for s in sol.states]
        assert assert_consistent(states, raw, own)["residual"] < 1e-12
        with pytest.raises(ValueError, match="not stationary"):
            assert_consistent(states, raw, other)


def test_the_start_window_pairing_is_refused(vv_substrate, space):
    # the defect's shape: the CI vectors of the CONVERGED window placed
    # on the START window's columns.  Clause (1) catches it as written
    # (the set is not orthonormal); clause (2) catches it even when
    # the foreign columns are re-orthonormalized
    sol = pinned_sa(vv_substrate, space, TERM)
    converged = sol.states[0].mo_coeff
    start = space.active
    # the optimizer moved the window (otherwise the test is vacuous)
    cos = np.linalg.svd(start.T @ vv_substrate.mf.get_ovlp()
                        @ sol.states[0].active, compute_uv=False)
    assert cos.min() < 0.99

    def franken(mo):
        out = []
        for st in sol.states:
            mc = object.__new__(type(st.mc))
            mc.__dict__.update(st.mc.__dict__)
            mc.mo_coeff = mo
            out.append(State(mc, st.root, st.irrep))
        return out

    swapped = np.array(converged)
    swapped[:, 2:5] = start
    with pytest.raises(ValueError, match="not S-orthonormal"):
        assert_consistent(franken(swapped), space, "averaged")
    s = vv_substrate.mf.get_ovlp()
    orthonormal_set = lowdin(swapped, s)
    with pytest.raises(ValueError, match="not stationary in its own orbitals"):
        assert_consistent(franken(orthonormal_set), space, "averaged")
    assert assert_consistent(franken(converged), space, "averaged")["residual"] < 1e-12


def test_the_partition_must_be_the_active_spaces(space, vv_substrate):
    sol = free_casci(vv_substrate, space)
    # the same shells, another sector: a legitimate space, not the one
    # the solution was solved on
    core = space.core
    other = window_from_shells(vv_substrate.mol, vv_substrate.mf, SHELLS,
                               core, (1, 1)).space
    with pytest.raises(ValueError, match="partition"):
        assert_consistent(list(sol.states), other)


# ------------------------------------------------ the routes against each other

def test_the_free_and_the_pinned_routes_agree_on_the_frozen_window(frozen):
    free, pinned = frozen
    assert len(pinned.states) == 3                 # the three 3P components
    assert abs(free.states[0].state.e_ref - pinned.states[0].state.e_ref) < 1e-10
    assert np.ptp([p.state.e_ref for p in pinned.states]) < 1e-10
    # the same E(2) through the two pricing adapters, too
    assert abs(free.states[0].e2 - np.mean(pinned.e2)) < 1e-9
    assert all(abs(p.l2 - 2.0) < 1e-9 and abs(p.s2 - 2.0) < 1e-9
               for p in list(free.states) + list(pinned.states))


def test_the_state_averages_land_the_same_ensemble(vv_substrate, space):
    free = free_sa(vv_substrate, space, nroots=3)
    pinned = pinned_sa(vv_substrate, space, TERM)
    # PySCF's state average IS the mean of its root energies
    assert abs(free.ensemble - np.mean([s.e_ref for s in free.states])) < 1e-10
    assert abs(free.ensemble - pinned.ensemble) < 1e-8
    # the variational ordering: the single-root optimum lies at or
    # below the ensemble (it may break the term to get there)
    assert free_casscf(vv_substrate, space).states[0].e_ref <= free.ensemble + 1e-12


def test_the_single_root_block_carries_its_bare_vector(vv_substrate, space):
    # mrpt's load_ci returns mc.ci as it is when nroots == 1: a
    # single-root block must hold the (nsa, nsb) vector, not a list
    sol = pinned_casci(vv_substrate, space, TERM)
    for st in sol.states:
        assert np.shape(st.ci) == (3, 1)       # C(3,2) alpha strings, 1 beta
        assert price_classes(st).e_corr < 0


def test_the_pricing_adapters_agree(vv_substrate, space):
    sol = free_sa(vv_substrate, space, nroots=3)
    for st in sol.states:
        assert abs(price_pyscf(st) - price_classes(st).e_corr) < 1e-9
    by_kernel, by_classes = sol.price(), sol.price(how="classes")
    assert by_kernel.solution.route is Route.FREE and by_kernel.states[0].classes is None
    assert len(by_classes.states[0].classes) == 8      # the Koopmans classes
    assert by_classes.states[0].classes[0].label == "Sr"


def test_the_optimizer_leaks_its_core_and_it_is_measured(vv_substrate, space):
    # a space used as built does not leak; the optimizer's returned
    # core block sits off the frozen span at its convergence noise
    assert free_casci(vv_substrate, space).certificate["core_leak"] < 1e-13
    pinned = pinned_sa(vv_substrate, space, TERM)
    assert 0.0 <= pinned.certificate["core_leak"] < 1e-4
    assert 0.0 <= pinned.certificate["readout_shift"] < 1e-5
    # the readout describes the optimizer's solution: its component
    # mean is the ensemble (each state's core bookkeeping is the core
    # its readout folded -- a purified-core constant sits 1e-06 off)
    assert pinned.certificate["ensemble_dev"] < 1e-8


# ------------------------------------------------------------ the row conventions

def test_a_free_row_carries_its_first_root_and_a_pinned_row_the_component_mean(
        vv_substrate, space):
    free = free_sa(vv_substrate, space, nroots=3).price().row("(x)")
    pinned = pinned_sa(vv_substrate, space, TERM).price().row("(x)")
    assert (free.method, free.route) == ("sa-casscf", Route.FREE)
    assert (pinned.method, pinned.route) == ("sa-casscf", Route.PINNED)
    assert free.key == "sa-casscf|free@pur|(x)"
    assert pinned.key == "sa-casscf|pinned@pur|(x)"
    sol = free_sa(vv_substrate, space, nroots=3)
    priced = sol.price()
    assert free.e_method == pytest.approx(priced.states[0].state.e_ref)
    assert free.e2 == pytest.approx(priced.states[0].e2)
    assert free.e_total == pytest.approx(free.e_method + free.e2)
    p = pinned_sa(vv_substrate, space, TERM).price()
    assert pinned.e_method == pytest.approx(p.solution.ensemble)
    assert pinned.e2 == pytest.approx(np.mean(p.e2))
    assert pinned.e_total == pytest.approx(pinned.e_method + pinned.e2)


def test_occupations_and_the_empty_active_orbitals(vv_substrate, space):
    # the frozen 3P ground of the 2p^2 window (px^1 py^1, Ms = 1) has
    # its p_z empty: one active orbital below PySCF's threshold
    from vv.channels import Channel, channel_block, virtual_spectrum
    from vv.pricing import (FRAC_OCC_THRESHOLD, occupations, partition_as_solved,
                            resorted)
    from vv.windows import window_with_channels

    st = free_casci(vv_substrate, space).states[0]
    occ = occupations(st)
    assert occ.shape == (3,) and np.all(np.diff(occ) <= 1e-12)
    assert occ.sum() == pytest.approx(2.0)                     # the active electrons
    assert occ[:2] == pytest.approx([1.0, 1.0]) and occ[2] < FRAC_OCC_THRESHOLD
    assert resorted(st) == 1                                  # observed: p_z at 0.0


def test_the_ensemble_occupations_are_the_terms(vv_substrate, space):
    # one state: the ensemble IS that state.  The term's three 3P
    # components each leave THEIR OWN p member empty ([1, 1, 0] in
    # three different gauges); their ensemble reads the shell,
    # 2/3 each -- the rotation-invariant reading a single component
    # cannot give
    from vv.pricing import ensemble_occupations, occupations

    st = free_casci(vv_substrate, space).states[0]
    assert np.array_equal(ensemble_occupations([st]), occupations(st))
    sol = free_sa(vv_substrate, space, nroots=3)
    occ = ensemble_occupations(sol.states)
    assert occ.shape == (3,) and occ.sum() == pytest.approx(2.0)
    assert np.ptp(occ) < 1e-6                                  # observed: 2/3 each
    assert all(np.ptp(occupations(s)) > 0.9 for s in sol.states)


def test_an_empty_active_orbital_is_repartitioned_by_the_prelude(vv_substrate,
                                                                space):
    # THE PARTITION hazard, measured: a non-coupling s orbital beside
    # the window leaves the frozen energy and the term unchanged, yet
    # PySCF's default prelude moves E(2) by ~100 mEh (a second empty
    # slot, filled by the next-lowest virtual); with the window priced
    # as solved the two readings differ by < 1 mEh (observed 0.57)
    from vv.channels import Channel, channel_block, virtual_spectrum
    from vv.pricing import partition_as_solved, resorted
    from vv.windows import window_with_channels

    j = next(r["index"] for r in virtual_spectrum(vv_substrate) if r["l"] == "s")
    built = ladder.visible_window(vv_substrate, (("2p", 3),), SECTOR)
    extended = window_with_channels(
        vv_substrate, built, [channel_block(vv_substrate, Channel("4s", (j,), ("3s",)))])
    a = free_casci(vv_substrate, space).states[0]
    b = free_casci(vv_substrate, extended.space).states[0]
    assert abs(b.e_ref - a.e_ref) < 1e-10                 # a spectator
    assert resorted(a) == 1 and resorted(b) == 2
    default = price_pyscf(b) - price_pyscf(a)
    assert default > 0.05                                  # observed +0.1007 Eh
    with partition_as_solved():
        solved = price_pyscf(b) - price_pyscf(a)
        assert abs(price_pyscf(a) - price_classes(a).e_corr) < 1e-9
    assert abs(solved) < 1e-3                              # observed -0.00057 Eh
    # the context restores PySCF's convention
    assert resorted(b) == 2


def test_meters_without_pricing(vv_substrate, space):
    sol = free_sa(vv_substrate, space, nroots=3)
    meters = sol.meters()
    assert len(meters) == 3
    assert all(abs(l2 - 2.0) < 1e-9 and abs(s2 - 2.0) < 1e-9 for l2, s2 in meters)
    assert len(sol.meters(roots=[1])) == 1


# ------------------------------------------------------------ the radial route

EXPECT = (2.0, 2.0)   # the 3P term's (<L^2>, <S^2>)


@pytest.fixture(scope="module")
def d_window(vv_substrate):
    """The 2p window with a d channel beside it (the reference's five
    d virtuals, found by character)."""
    cols = tuple(r["index"] for r in virtual_spectrum(vv_substrate, below=3.0)
                 if r["l"] == "d")
    built = ladder.visible_window(vv_substrate, SHELLS, SECTOR)
    return window_with_channels(
        vv_substrate, built,
        [channel_block(vv_substrate, Channel("3d", cols, ("3d",),
                                             tail=0.5))]).space


def test_the_radial_state_average_is_the_free_one_in_a_closed_window(
        vv_substrate, space):
    # constrained to the composition, the state average lands the free
    # route's ensemble (observed 2e-11 Eh apart) in an EXACTLY closed
    # window (observed 1.2e-15; the free route leaves 2.1e-05), the
    # core untouched (observed 3e-16); the 3-dim sector holds no
    # level above the term
    free = free_sa(vv_substrate, space, nroots=3)
    radial = radial_sa(vv_substrate, space, EXPECT, nroots=3)
    assert radial.route is Route.RADIAL and radial.method == "sa-casscf"
    assert abs(radial.ensemble - free.ensemble) < 1e-9
    assert abs(radial.ensemble
               - np.mean([s.e_ref for s in radial.states])) < 1e-12
    assert all(abs(l2 - 2.0) < 1e-9 and abs(s2 - 2.0) < 1e-9
               for l2, s2 in radial.meters())
    assert radial.certificate["closure"] < 1e-12
    assert radial.certificate["core_leak"] < 1e-12
    assert np.isnan(radial.certificate["level_gap"])


def test_the_radial_route_keeps_a_channel_s_composition(vv_substrate,
                                                        d_window):
    # beside a d channel both routes land one ensemble (observed
    # 2.4e-08 Eh apart); the radial window's added columns stay d
    # (l-weight 1.000) and the window closes under rotations; the next
    # level of the window sits far above the term (observed 1268 mEh)
    mol, s = vv_substrate.mol, vv_substrate.mf.get_ovlp()
    free = free_sa(vv_substrate, d_window, nroots=3)
    radial = radial_sa(vv_substrate, d_window, EXPECT, nroots=3)
    assert abs(radial.ensemble - free.ensemble) < 1e-7
    _, w = shell_weights(mol, radial.states[0].active, s)
    assert np.abs(w[3:, 2] - 1.0).max() < 1e-10
    assert np.abs(w[3:, :2]).max() < 1e-10
    assert radial.certificate["closure"] < 1e-9
    assert radial.certificate["level_gap"] > 1.0
    assert radial.price().states[0].e2 < 0.0          # a priced radial state


def test_the_term_seed_reads_the_components_and_refuses_a_larger_count(
        vv_substrate, space):
    seed = term_seed(vv_substrate, space, EXPECT, nroots=3)
    assert len(seed) == 3 and all(c.shape == (3, 1) for c in seed)
    with pytest.raises(ValueError, match=r"holds 0 complete level\(s\) "
                                         r"of the term \(3 of its roots"):
        term_seed(vv_substrate, space, EXPECT, nroots=4, margin=0)
    with pytest.raises(ValueError, match=r"holds 0 complete level\(s\) "
                                         r"of the term \(0 of its roots"):
        term_seed(vv_substrate, space, (6.0, 0.0), nroots=2, margin=0)


def test_the_trap_check_refuses_a_tracked_set_that_is_not_the_lowest(
        vv_substrate, space, d_window):
    # the tracked ensemble must be the fresh solve's lowest level AND
    # the declared term
    low = free_sa(vv_substrate, d_window, nroots=3)
    high = free_sa(vv_substrate, space, nroots=3)
    mo = np.asarray(low.states[0].mo_coeff)
    e_high = float(np.mean([s.e_ref for s in high.states]))
    e_low = float(np.mean([s.e_ref for s in low.states]))
    with pytest.raises(ValueError, match="Eh from the tracked ensemble"):
        routes._tracked_level(vv_substrate, d_window, mo, EXPECT, 3, e_high)
    with pytest.raises(ValueError, match="max term deviation"):
        routes._tracked_level(vv_substrate, d_window, mo, (6.0, 0.0), 3,
                              e_low)
    below, above, which, picture = routes._tracked_level(
        vv_substrate, d_window, mo, EXPECT, 3, e_low)
    assert np.isnan(below) and above > 1.0        # the lowest: nothing below
    assert which == 0 and picture == ()


def test_the_cold_solve_is_an_outright_diagonalization_where_the_sector_allows(
        vv_substrate, space, monkeypatch):
    # up to FULL_DIM determinants the cold solve asks PySCF for its
    # outright diagonalization (every determinant in the P-space): no
    # Davidson guess can then miss a component of a degenerate term
    # (observed in a closed U14e window: 14 of 17 with a Davidson).
    # Beyond it the solve is a Davidson again -- the branch forced here
    seen = {}
    real = routes._readout

    def spy(mf, sp, mo, nroots, ci0=None, exact=False):
        seen["exact"] = exact
        return real(mf, sp, mo, nroots, ci0=ci0, exact=exact)

    monkeypatch.setattr(routes, "_readout", spy)
    states, meters = routes._cold(vv_substrate, space, space.mo, 3)
    assert seen["exact"] is True                      # 3 determinants
    assert [round(x[0], 6) for x in meters] == [2.0, 2.0, 2.0]
    monkeypatch.setattr(routes, "FULL_DIM", 2)
    states, meters = routes._cold(vv_substrate, space, space.mo, 3)
    assert seen["exact"] is False
    assert [round(x[0], 6) for x in meters] == [2.0, 2.0, 2.0]


def test_the_exact_readout_is_the_dense_diagonalization_of_the_sector(
        vv_substrate, d_window):
    # the swapped dense eigensolver lands PySCF's own: the exact
    # readout's roots equal scipy.linalg.eigh's (the default driver it
    # replaces -- measured unfinished after 40 min on 16731
    # determinants where numpy's takes 32 s) of the P-space Hamiltonian
    # over every determinant
    states, _m = routes._cold(vv_substrate, d_window, d_window.mo, 5)
    assert states[0].mc.fcisolver.eig is routes._dense_eigh
    h1, eri = routes.cas_hamiltonian(vv_substrate.mol, vv_substrate.mf,
                                     d_window.active, d_window.core, "raw")
    hdiag = fci.direct_spin1.make_hdiag(h1, eri, d_window.ncas,
                                        d_window.sector, compress=False).ravel()
    _addr, h0 = fci.direct_spin1.pspace(h1, eri, d_window.ncas,
                                        d_window.sector, hdiag, hdiag.size)
    w, _v = scipy.linalg.eigh(h0)
    assert len(states) == 5
    assert np.allclose([st.e_cas for st in states], w[:5], atol=1e-10)


def test_the_trap_check_refuses_a_split_level(vv_substrate, space,
                                              monkeypatch):
    # a lowest level that is not one degenerate term -- a forced
    # reading (no window of this reference splits it): one root
    # lifted by 1e-05 Eh
    states, meters = routes._cold(vv_substrate, space, space.mo, 3)
    split = copy.copy(states[0].mc)
    split.e_cas = np.asarray(states[0].mc.e_cas) + np.array([0.0, 0.0, 1e-05])
    lifted = [State(split, k) for k in range(3)]
    monkeypatch.setattr(routes, "_cold", lambda *a, **k: (lifted, meters))
    tracked = float(np.mean([s.e_ref for s in states]))
    with pytest.raises(ValueError, match="spread 0.0100 mEh"):
        routes._tracked_level(vv_substrate, space, space.mo, EXPECT, 3,
                              tracked)


def test_the_levels_of_a_term_are_its_occurrences_told_apart_by_energy(
        vv_substrate, d_window):
    # the 2p + 3d window, two electrons of Ms = 1: the 3P (<L^2>,
    # <S^2>) is carried by three configurations -- 2p^2, 2p 3d, 3d^2
    # -- three levels of 3 roots; 3D is one level of 5; 3F two of 7
    # (2p 3d and 3d^2); together the sector's every root
    dim = len(routes._cold(vv_substrate, d_window, d_window.mo, 100)[0])
    states, meters = routes._cold(vv_substrate, d_window, d_window.mo, dim)
    p3 = routes.term_levels(states, meters, (2.0, 2.0), 3)
    d3 = routes.term_levels(states, meters, (6.0, 2.0), 5)
    f3 = routes.term_levels(states, meters, (12.0, 2.0), 7)
    assert sorted(len(c) for c in p3) == [3, 3, 3]
    assert [len(c) for c in d3] == [5]
    assert sorted(len(c) for c in f3) == [7, 7]
    every = sorted(k for c in p3 + d3 + f3 for k in c)
    assert every == list(range(dim))
    # the levels are ordered by energy, and the ground is 2p^2's 3P
    e = [[states[k].e_ref for k in c] for c in p3]
    assert all(max(x) < min(y) for x, y in zip(e, e[1:]))
    assert p3[0] == [0, 1, 2]


def test_the_seed_deepens_until_the_level_is_complete(vv_substrate,
                                                      d_window, monkeypatch):
    # a solve too shallow to hold the level doubles its root count up
    # to the whole sector: at margin 0 the seed of the third 3P walks
    # the schedule below to the sector's full width
    dim = len(routes._cold(vv_substrate, d_window, d_window.mo, 100)[0])
    calls = []
    real = routes._cold

    def spy(sub, space, mo, nroots, **kw):
        calls.append(nroots)
        return real(sub, space, mo, nroots, **kw)

    monkeypatch.setattr(routes, "_cold", spy)
    seed = term_seed(vv_substrate, d_window, EXPECT, nroots=3, level=2,
                     margin=0)
    assert len(seed) == 3
    assert calls[-1] == dim
    assert calls == [3, 6, 12, 24, dim]            # the last step is the cap


def test_the_excited_form_tracks_the_terms_second_level_and_discloses_its_neighbours(
        vv_substrate, d_window):
    # an excited term: the second 3P of the window is tracked from its
    # own seed and stays that level -- 3 degenerate roots at (2, 2)
    # above the ground one -- and the states below it are disclosed,
    # not refused, with the level the tracking ends on
    ground = free_sa(vv_substrate, d_window, nroots=3)
    excited = radial_sa(vv_substrate, d_window, EXPECT, nroots=3, level=1,
                        strict=False)
    assert all(abs(l2 - 2.0) < 1e-9 and abs(s2 - 2.0) < 1e-9
               for l2, s2 in excited.meters())
    assert excited.ensemble > ground.ensemble
    assert excited.certificate["level_below"] > 0.0
    assert excited.certificate["level_gap"] > 0.0
    assert excited.certificate["level_tracked"] == 1
    assert len(excited.certificate["level_picture"]) == 3
    # the ground-term route itself: nothing below the tracked level
    strict = radial_sa(vv_substrate, d_window, EXPECT, nroots=3)
    assert np.isnan(strict.certificate["level_below"])
    assert strict.certificate["level_tracked"] == 0
    assert strict.certificate["level_picture"] == ()


def test_a_split_tracked_level_is_pictured_not_refused(vv_substrate, space,
                                                     monkeypatch):
    # the forced split of the strict pin, read the excited way: the
    # picture holds the term's three roots at the tracked energy with
    # their splitting, no complete level carries it, nothing is refused
    states, meters = routes._cold(vv_substrate, space, space.mo, 3)
    split = copy.copy(states[0].mc)
    split.e_cas = np.asarray(states[0].mc.e_cas) + np.array([0.0, 0.0, 1e-05])
    lifted = [State(split, k) for k in range(3)]
    monkeypatch.setattr(routes, "_cold", lambda *a, **k: (lifted, meters))
    tracked = float(np.mean([s.e_ref for s in lifted]))
    below, above, which, picture = routes._tracked_level(
        vv_substrate, space, space.mo, EXPECT, 3, tracked, strict=False)
    assert which is None
    assert np.allclose([x[0] for x in picture], [-0.0033333] * 2 + [0.0066667])
    assert np.isnan(below) and np.isnan(above)     # the sector's only roots


def test_the_excited_form_refuses_what_it_should(vv_substrate, d_window):
    # a level the window does not hold (the seed); a tracked ensemble
    # that is not one complete level of the term in the converged
    # window (an energy between two of its levels)
    mo = d_window.mo
    with pytest.raises(ValueError, match="holds 3 complete level"):
        term_seed(vv_substrate, d_window, EXPECT, nroots=3, level=3)
    states, meters = routes._cold(vv_substrate, d_window, mo, 28)
    p3 = [c for c in routes.term_levels(states, meters, EXPECT, 3)
          if len(c) == 3]
    e = [float(np.mean([states[k].e_ref for k in c])) for c in p3]
    # an energy no level of the term carries: an empty picture, no
    # level, no gaps -- reported, not refused
    below, above, which, picture = routes._tracked_level(
        vv_substrate, d_window, mo, EXPECT, 3, (e[0] + e[1]) / 2,
        strict=False)
    assert (np.isnan(below) and np.isnan(above) and which is None
            and picture == ())
    # the tracking ends on the level that carries its energy, whichever
    # its index: the seed's level is not demanded
    below, above, which, picture = routes._tracked_level(
        vv_substrate, d_window, mo, EXPECT, 3, e[1], strict=False)
    assert which == 1 and below > 0.0 and above > 0.0
    assert len(picture) == 3 and max(abs(x[0]) for x in picture) < 1e-3
    below, above, which, picture = routes._tracked_level(
        vv_substrate, d_window, mo, EXPECT, 3, e[2], strict=False)
    assert which == 2 and below > 0.0


# ------------------------------------------- the spin hold, the parity, the purity

SINGLET = (6.0, 0.0)     # the 1D term of the 2p^2 window: (<L^2>, <S^2>)
TRIPLET = (2.0, 2.0)


@pytest.fixture(scope="module")
def space11(vv_substrate):
    """The 2p window in the (1, 1) sector -- 9 determinants: 3P (3
    roots) the ground, 1D (5 roots) and 1S (1 root) above."""
    return ladder.visible_window(vv_substrate, SHELLS, (1, 1)).space


def _level(states, meters, term):
    hit = [st.e_ref for st, m in zip(states, meters)
           if routes._dev(m, term) <= routes.SEED_DEV]
    return float(np.mean(hit)), len(hit)


def test_the_hold_tracks_a_term_above_another_spin(vv_substrate, space11):
    # 1D is held over the triplet by its spin: every root reads (6, 0)
    # at one energy -- the 1D level of the CONVERGED window (the trap
    # check's certificate), variational against the start window's
    # (observed 281 mEh lower: the constrained radial relaxation);
    # the triplet below is named
    states, meters = routes._cold(vv_substrate, space11, space11.mo, 9)
    e_frozen, n = _level(states, meters, SINGLET)
    assert n == 5
    sol = radial_sa(vv_substrate, space11, SINGLET, nroots=5, spin=0)
    assert sol.certificate["spin"] == 0 and sol.nroots == 5
    assert all(abs(l2 - 6.0) < 1e-9 and abs(s2) < 1e-9
               for l2, s2 in sol.meters())
    assert sol.ensemble <= e_frozen + routes.TRAP_TOL
    assert abs(sol.ensemble
               - np.mean([s.e_ref for s in sol.states])) < 1e-12
    count, gap = sol.certificate["foreign_below"]
    assert count == 3                                # the triplet
    assert abs(gap - 57.398) < 1e-2                  # observed 57.398 mEh
    assert np.isnan(sol.certificate["level_below"])     # no singlet below
    assert abs(sol.certificate["level_gap"] - 86.097) < 1e-2   # the 1S, observed
    assert sol.certificate["level_tracked"] == 0
    assert sol.certificate["closure"] < 1e-12            # observed 1.3e-15


def test_the_held_states_are_plain(vv_substrate, space11):
    # born on a plain CASCI object: the plain expectation is the stored
    # energy, no solver of the states carries the penalty, the pricers
    # agree on them
    sol = radial_sa(vv_substrate, space11, SINGLET, nroots=5, spin=0)
    for st in sol.states:
        assert not isinstance(st.mc.fcisolver, fci.addons.SpinPenaltyFCISolver)
        assert abs(energy_expectation(st.mol, st.mf, st.active, st.core,
                                      st.nelecas, st.ci) - st.e_cas) < 1e-12
        assert abs(price_pyscf(st) - price_classes(st).e_corr) < 1e-9
    assert sol.certificate["residual"] < 1e-12
    assert sol.certificate["purity"][0] < 1e-10     # observed 0.0
    assert sol.certificate["purity"][1] < 1e-10     # observed 4.8e-29


def test_the_hold_refuses_what_it_should(vv_substrate, space11):
    with pytest.raises(ValueError, match="the term's key reads"):
        radial_sa(vv_substrate, space11, TRIPLET, nroots=3, spin=0)
    with pytest.raises(ValueError, match="not the sector's lowest spin"):
        radial_sa(vv_substrate, space11, TRIPLET, nroots=3, spin=1)
    with pytest.raises(ValueError, match="S = Ms only"):
        held_solver(vv_substrate.mol, (1, 1), 1)
    assert abs(SPIN_SHIFT * (2.0 - 0.0) - 2.0) < 1e-12   # the triplet's seat, Eh


def test_with_nothing_to_hold_the_hold_is_the_plain_route(vv_substrate,
                                                          space):
    # the (2, 0) sector holds S = 1 only: the penalty is identically 0
    plain = radial_sa(vv_substrate, space, EXPECT, nroots=3)
    held = radial_sa(vv_substrate, space, EXPECT, nroots=3, spin=1)
    assert held.ensemble == plain.ensemble             # observed identical
    count, gap = held.certificate["foreign_below"]
    assert count == 0 and np.isnan(gap)             # the sector's only spin
    assert not isinstance(held.states[0].mc.fcisolver,
                          fci.addons.SpinPenaltyFCISolver)


def test_the_parity_meter_is_the_dense_operator_s_diagonal(vv_substrate,
                                                           d_window):
    # on an l-pure window (p odd, d even: both signs present) the
    # diagonal rule equals <D|Lambda^N(Pi)|D> of the dense operator,
    # root by root
    states, meters = routes._cold(vv_substrate, d_window, d_window.mo, 9,
                                  parity=True)
    dense = parity_operator(vv_substrate.mol, d_window.active, *SECTOR)
    assert np.allclose(np.diag(dense), np.round(np.diag(dense)))
    assert set(np.round(np.diag(dense))) == {-1.0, 1.0}
    for st, m in zip(states, meters):
        w = ci_in_detbasis_order(st.ci.ravel(), d_window.ncas, *SECTOR)
        assert abs(m[2] - w @ dense @ w) < 1e-10
        assert abs(abs(m[2]) - 1.0) < 1e-6              # a closed window
    mixed = np.array(d_window.active)             # a column half p, half d
    mixed[:, 0] = (mixed[:, 0] + mixed[:, 3]) / np.sqrt(2.0)
    with pytest.raises(ValueError, match=r"column\(s\) \[0\] lie outside"):
        routes._column_ls(vv_substrate.mol, vv_substrate.mf.get_ovlp(), mixed)


def test_the_purity_separates_a_component_from_a_mixture(vv_substrate,
                                                         d_window):
    # a converged root carries no variance; a mixture of two terms can
    # read a THIRD term's <L^2> exactly (here 6.0 = L(L+1) of L = 2)
    # and still shows its variance -- the expectation alone cannot
    mol = vv_substrate.mol
    states, meters = routes._cold(vv_substrate, d_window, d_window.mo, 28)
    m = Meters(mol, d_window.active, SECTOR)
    assert all(max(m.purity(st.ci)) < 1e-10 for st in states)   # observed 0.0
    by_l2 = {round(x[0], 6): st for st, x in zip(states, meters)}
    p, f = by_l2[2.0], by_l2[12.0]                  # the 3P and the 3F
    mix = np.sqrt(0.6) * p.ci.ravel() + np.sqrt(0.4) * f.ci.ravel()
    assert abs(m.of(mix)[0] - 6.0) < 1e-9           # it reads "L = 2"
    var_l2, var_s2 = m.purity(mix)
    assert abs(var_l2 - (0.6 * 4.0 + 0.4 * 144.0 - 36.0)) < 1e-8   # 16.8
    assert var_s2 < 1e-10                           # both S = 1


# ------------------------------- the eigenvector residual, the memory cap, the tie

def test_the_residual_separates_an_eigenvector_from_a_mixture(vv_substrate,
                                                              d_window):
    # <Psi|H|Psi> = E holds for a MIXTURE whose stored energy is its own
    # expectation (the certificate's first clause lets it through);
    # ||(H - E) Psi|| refuses it -- for two roots, |Ea - Eb| / 2
    assert free_casci(vv_substrate, d_window).certificate["eigvec"] < 1e-8   # observed 5.9e-10
    states, _m = routes._cold(vv_substrate, d_window, d_window.mo, 28)
    a, b = states[0], states[3]                 # two different levels
    mix = copy.copy(a.mc)
    mix.ci = (a.ci + b.ci) / np.sqrt(2.0)
    mix.e_cas = energy_expectation(a.mol, a.mf, a.active, a.core,
                                   a.nelecas, mix.ci)
    assert assert_consistent([State(mix, 0)], d_window)["residual"] < 1e-12
    res = routes.residual_norm([State(mix, 0)])
    assert abs(res - abs(a.e_cas - b.e_cas) / 2) < 1e-6


def test_the_exact_readout_refuses_beyond_the_memory_cap(vv_substrate, space,
                                                         monkeypatch):
    # three dim^2 doubles against a quarter of what is available
    monkeypatch.setattr(routes, "_available_bytes", lambda: 512)
    with pytest.raises(ValueError, match="GiB"):
        routes._readout(vv_substrate.mf, space, space.mo, 3, exact=True)
    monkeypatch.setattr(routes, "_available_bytes", lambda: 0)   # unknown
    cas = routes._readout(vv_substrate.mf, space, space.mo, 3, exact=True)
    assert int(np.atleast_1d(cas.e_cas).size) == 3


def test_the_tied_parameterization_is_the_free_one_on_a_complete_ensemble(
        vv_substrate, space11):
    # the 1D ensemble is complete: the per-(l, m) mask keeps the tie by
    # the ensemble's own invariance, and the tied parameterization
    # lands the same optimum
    plain = radial_sa(vv_substrate, space11, SINGLET, nroots=5, spin=0)
    tied = radial_sa(vv_substrate, space11, SINGLET, nroots=5, spin=0,
                     tie=True)
    assert tied.ensemble == plain.ensemble                      # observed identical
    assert plain.certificate["anisotropy"] < 1e-12                # observed 3.2e-16
    assert tied.certificate["anisotropy"] < 1e-12                 # observed 0.0



def test_a_row_takes_its_marker_and_may_be_filed_under_another_column(
        vv_substrate, space):
    # the term-resolved solutions of the constrained route enter the
    # held section with the m-tied marker; the pinned convention is
    # kept for a pinned row whatever its column
    priced = free_casci(vv_substrate, space).price()
    row = priced.row("(6,13)m ⁵L°", note="†", route=Route.HELD)
    assert row.route is Route.HELD and row.note == "†"
    assert (row.e_method, row.e2) == (priced.states[0].state.e_ref,
                                      priced.states[0].e2)     # root 0
    plain = priced.row("(4,12)")
    assert plain.route is Route.FREE and plain.note == ""
