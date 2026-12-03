"""The occupation sectors of a CI expansion (scripts/u14e/vv/sectors.py):
on exact two-orbital states (s^2, a^2, s^1 a^1, their mixtures, with
real and complex amplitudes) the count, the number operator and
PySCF's strings and reduced density matrices agree with the textbook
probabilities; on the frozen carbon reference's [2s, 2p] window (no
SCF) the three-quantum 3P components carry one law of N_2s, the
constructions agree on every root, and the two-shell identity
Cov(N_2s, N_2p) = -Var(N_2s) holds; PySCF's reduced-density kernels
misread a complex CI vector and are refused there; a sector-mixed
column is refused."""

import numpy as np
import pytest
from pyscf.fci import cistring

from atomterm.detbasis import determinant_basis
from atomterm.operators import ci_in_detbasis_order

from vv import sectors
from vv.cases import visible_window
from vv.routes import _cold

pytestmark = pytest.mark.fast

# two orbitals -- 0 = s, 1 = a -- two electrons, one per spin
NORB, NELEC, J = 2, (1, 1), 0
STRA = cistring.make_strings(range(NORB), 1)
DETS = determinant_basis(NORB, *NELEC)


def _ci(**amplitudes):
    """A CI vector in PySCF's order from ``sa_sb`` amplitudes (the
    determinants' occupation strings in binary, alpha then beta)."""
    c = np.zeros((len(STRA), len(STRA)), dtype=complex)
    for name, w in amplitudes.items():
        sa, sb = int(name[:NORB], 2), int(name[NORB:], 2)
        c[list(STRA).index(sa), list(STRA).index(sb)] += w
    return c


S2 = {"0101": 1.0}                 # both electrons in the s orbital
A2 = {"1010": 1.0}
SA = {"0110": 1 / np.sqrt(2), "1001": 1 / np.sqrt(2)}   # s^1 a^1, Ms = 0
P_S2, P_A2, P_SA = (0, 0, 1), (1, 0, 0), (0, 1, 0)


@pytest.mark.parametrize("amplitudes, want", [
    (S2, P_S2), (A2, P_A2), (SA, P_SA),
    ({"0101": np.sqrt(0.6), "1010": np.sqrt(0.4)}, (0.4, 0, 0.6)),
    ({"0101": 0.3, "0110": 0.4, "1001": -0.4, "1010": 0.59 ** 0.5},
     (0.59, 0.32, 0.09)),
    ({"0101": np.exp(0.7j) * np.sqrt(0.6), "1010": 1j * np.sqrt(0.4)}, (0.4, 0, 0.6)),
    ({"0110": np.exp(0.3j) / np.sqrt(2), "1001": np.exp(-0.9j) / np.sqrt(2)}, P_SA),
], ids=["s2", "a2", "s1a1", "s2+a2", "all-four", "complex-s2+a2", "complex-s1a1"])
def test_exact_states_the_constructions_agree_with_the_textbook(amplitudes, want):
    ci = _ci(**amplitudes)
    assert abs(np.vdot(ci, ci).real - 1.0) < 1e-14
    read = sectors.orbital_sectors(DETS, ci, J, NORB, NELEC)
    assert read["p"] == pytest.approx(want, abs=1e-13)
    assert read["deviation"] < 1e-13
    assert np.iscomplexobj(ci) == (read["rdm"] is None)


def test_the_pySCF_strings_agree_with_atomterm_determinants():
    # the bridge between the two orderings, read through the count
    assert sectors.pyscf_counts(_ci(**SA), NORB, NELEC, J) == pytest.approx(P_SA)
    assert sectors.column_counts(DETS, ci_in_detbasis_order(_ci(**SA), NORB, *NELEC), J, NORB) == pytest.approx(P_SA)


def test_the_number_operator_gives_the_moments_of_a_0_1_2_variable():
    n, n2 = sectors.number_moments(DETS, ci_in_detbasis_order(_ci(**S2), NORB, *NELEC), J, NORB)
    assert (n, n2) == pytest.approx((2.0, 4.0))
    n, n2 = sectors.number_moments(DETS, ci_in_detbasis_order(_ci(**SA), NORB, *NELEC), J, NORB)
    assert (n, n2) == pytest.approx((1.0, 1.0))
    assert sectors.sectors_from_moments(1.2, 2.4) == pytest.approx((0.4, 0, 0.6))   # p = (0.4, 0, 0.6)


def test_pyscf_reduced_densities_anchor_the_conventions_on_a_real_vector():
    assert sectors.rdm_sectors(_ci(**S2).real, NORB, NELEC, J) == pytest.approx(P_S2)
    assert sectors.rdm_sectors(_ci(**SA).real, NORB, NELEC, J) == pytest.approx(P_SA)


def test_pyscf_reduced_densities_are_refused_for_a_complex_vector():
    # observed in PySCF 2.13.1: <n_s> of s^1 a^1 reads 0.5 from a
    # complex-typed array of real entries (1.0 from the real one)
    from pyscf.fci import direct_spin1
    d1a, d1b = direct_spin1.make_rdm1s(_ci(**SA), NORB, NELEC)
    assert d1a[J, J] + d1b[J, J] == pytest.approx(0.5)
    with pytest.raises(ValueError, match="misread a complex"):
        sectors.rdm_sectors(_ci(**SA), NORB, NELEC, J)


def test_a_construction_disagreement_is_refused(monkeypatch):
    monkeypatch.setattr(sectors, "pyscf_counts", lambda *a: np.array([0.5, 0.5, 0.0]))
    with pytest.raises(ValueError, match="constructions disagree"):
        sectors.orbital_sectors(DETS, _ci(**S2), J, NORB, NELEC)


# ------------------------------------------- the frozen carbon reference's [2s, 2p]

@pytest.fixture(scope="module")
def sp_states(vv_substrate):
    """The [2s, 2p] window of the frozen carbon ROHF in the (3, 1)
    sector (Ms = 1): 16 determinants, every root solved."""
    # the family's own pure construction -- the frozen ROHF's open-shell
    # 2p columns come back rotated in the xy plane, not l-pure
    space = visible_window(vv_substrate, (("2s", 1), ("2p", 3)), (3, 1)).space
    states, meters = _cold(vv_substrate, space, space.mo, 16)
    return states, meters, space


def test_the_columns_are_named_by_their_angular_momentum(sp_states, vv_substrate):
    _, _, space = sp_states
    assert sectors.shell_of_columns(vv_substrate.mol, vv_substrate.mf.get_ovlp(), space.active) == [0, 1, 1, 1]


def test_a_sector_mixed_column_is_refused(sp_states, vv_substrate):
    _, _, space = sp_states
    mixed = np.array(space.active)
    mixed[:, 1] = (mixed[:, 1] + mixed[:, 0]) / np.sqrt(2.0)   # half 2s, half 2p
    with pytest.raises(ValueError, match="no sharp shell occupation"):
        sectors.shell_of_columns(vv_substrate.mol, vv_substrate.mf.get_ovlp(), mixed)


def test_every_root_passes_the_reconciled_constructions(sp_states):
    states, _, space = sp_states
    dets = determinant_basis(space.ncas, *space.sector)
    for st in states:
        read = sectors.orbital_sectors(dets, st.ci, 0, space.ncas, space.sector)
        assert read["deviation"] < 1e-11           # observed 6.7e-16


def test_three_terms_of_one_ls_key_are_told_apart_by_their_levels(sp_states):
    # nine roots read (L^2, S^2) = (2, 2) here: the 3P terms of 2s^2 2p^2,
    # 2s^1 2p^3 and 2s^0 2p^4 -- an expectation alone conflates them
    states, meters, space = sp_states
    keyed = [st for st, m in zip(states, meters) if abs(m[0] - 2.0) < 1e-9 and abs(m[1] - 2.0) < 1e-9]
    assert len(keyed) == 9
    dets = determinant_basis(space.ncas, *space.sector)
    laws = [sectors.orbital_sectors(dets, st.ci, 0, space.ncas, space.sector)["p"] for st in keyed]
    assert any(law[2] > 0.9 for law in laws)     # mostly 2s^2  (observed 0.966)
    assert any(law[1] > 0.9 for law in laws)     # 2s^1 2p^3: odd parity (observed 1.0)
    assert any(law[0] > 0.9 for law in laws)     # 2s^0 2p^4  (observed 0.966)
    # the particle-hole mirror: 2s^2 2p^2 and 2s^0 2p^4 carry the same law
    assert laws[0] == pytest.approx(laws[-1][::-1], abs=1e-12)


def test_the_components_of_the_ground_term_carry_one_law_of_n_2s(sp_states):
    # N_2s is a rotational scalar: the 3P ground term's components
    # (one degenerate level, selected by energy) share its law; and 2s^1
    # 2p^3 is of odd parity, so the single-occupation sector is closed
    states, meters, space = sp_states
    level = [st for st in states if abs(st.e_ref - states[0].e_ref) * 1e3 < 1e-6]
    assert len(level) == 3
    assert all(abs(m[0] - 2.0) < 1e-9 and abs(m[1] - 2.0) < 1e-9 for m in meters[:3])
    dets = determinant_basis(space.ncas, *space.sector)
    laws = np.array([sectors.orbital_sectors(dets, st.ci, 0, space.ncas, space.sector)["p"] for st in level])
    assert np.ptp(laws, axis=0).max() < 1e-9     # observed 6.7e-16
    assert laws[0][1] < 1e-12                     # observed 0.0
    assert laws[0][2] > 0.9                       # observed 0.966


def test_the_rigorous_bound_from_the_mean_alone_holds(sp_states):
    states, _, space = sp_states
    dets = determinant_basis(space.ncas, *space.sector)
    for st in states:
        p = sectors.orbital_sectors(dets, st.ci, 0, space.ncas, space.sector)
        n = p["n"]
        assert max(0.0, n - 1.0) - 1e-12 <= p["p"][2] <= n / 2.0 + 1e-12
        assert p["p"][1] + 2 * p["p"][2] == pytest.approx(n, abs=1e-12)
        assert p["p"].sum() == pytest.approx(1.0, abs=1e-12)
        assert (p["p"] >= -1e-14).all()


def test_the_joint_shell_law_conserves_the_electrons(sp_states):
    states, _, space = sp_states
    dets = determinant_basis(space.ncas, *space.sector)
    ls = [0, 1, 1, 1]
    for st in states:
        w = ci_in_detbasis_order(st.ci, space.ncas, *space.sector)
        dist = sectors.shell_distribution(dets, w, ls, space.ncas)
        assert sum(dist.values()) == pytest.approx(1.0, abs=1e-12)
        assert all(ns + np_ == 4 for ns, np_ in dist)
        # the one-orbital sectors are the joint law's marginals (N_2s + N_2p = 4)
        p = sectors.orbital_sectors(dets, st.ci, 0, space.ncas, space.sector)["p"]
        assert [dist.get(k, 0.0) for k in ((0, 4), (1, 3), (2, 2))] == pytest.approx(list(p), abs=1e-12)


def test_in_a_two_shell_window_the_covariance_is_minus_the_variance(sp_states):
    # N_2s + N_2p = 4 exactly: Cov(N_2s, N_2p) = -Var(N_2s)
    states, _, space = sp_states
    dets = determinant_basis(space.ncas, *space.sector)
    for st in states:
        dist = sectors.shell_distribution(dets, ci_in_detbasis_order(st.ci, space.ncas, *space.sector), [0, 1, 1, 1], space.ncas)
        mean, cov = sectors.shell_moments(dist)
        assert mean.sum() == pytest.approx(4.0)
        var = sectors.orbital_sectors(dets, st.ci, 0, space.ncas, space.sector)["var"]
        assert cov[0, 0] == pytest.approx(var, abs=1e-12)
        assert cov[0, 1] == pytest.approx(-var, abs=1e-12)
