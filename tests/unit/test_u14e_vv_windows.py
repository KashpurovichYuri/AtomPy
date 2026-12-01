"""The active spaces of the V&V library (scripts/u14e/vv/windows.py)
on the frozen carbon reference: the visible window IS the production
build (core + window elementwise, the complement by span) and closes
under rotations, the whole non-core space is an exact-by-construction
window (no complement at all), a wrong declared width is refused, the
matrix a space carries cannot be written to, a broken matrix or a
partition that misses electrons is refused, and the diagnostic
readings (survival norms, dominant labels, the s column, the core
pair count) are exact on constructed inputs, and the lm labels name a
column's (l, member) sector while the lm-pure basis is the same span
in sector-pure form -- refusing a sector-mixed window column and a
core off a closed span (no SCF; tests/carbon_reference.py)."""


import numpy as np
import pytest

from atomterm.core import purified_core_orbitals
from atomterm.windows import (build_full_mo, lm_sectors, lowdin,
                              select_shell_ao)

from vv.cases import core_pairs, visible_window
from vv.windows import (ActiveSpace, dominant_labels, lm_basis, lm_labels,
                        orthonormalize, pair_mo, s_column, survival_norms,
                        window_from_shells)

pytestmark = pytest.mark.fast

SECTOR = (2, 0)


@pytest.fixture(scope="module")
def core(vv_substrate):
    """The purified core of the frozen reference."""
    return purified_core_orbitals(vv_substrate.mol, vv_substrate.mf, 2)[0]


def test_the_visible_window_is_the_production_build(vv_substrate, core):
    built = window_from_shells(vv_substrate.mol, vv_substrate.mf, (("2p", 3),),
                               core, SECTOR)
    space = built.space
    mol, mf = vv_substrate.mol, vv_substrate.mf
    assert (space.ncore, space.ncas, space.sector) == (2, 3, SECTOR)
    assert "visible construction == production build_full_mo" in built.report[0]
    # core + window elementwise against the builder, independently here
    prod = build_full_mo(mf, [0, 1], select_shell_ao(mol, "2p"), c_core=core)
    assert np.abs(space.mo[:, :5] - prod[:, :5]).max() < 1e-12
    assert space.certify(mf) < 1e-13
    cl = space.closure(mol)
    assert cl["lz"] < 1e-13 and cl["lperp"] < 1e-13
    assert np.abs(space.core - core).max() == 0.0
    assert space.active.shape == (mol.nao, 3) and space.virtual.shape == (mol.nao, 9)


def test_the_whole_non_core_space_is_a_window(vv_substrate, core):
    # exact by construction: everything outside the core active (the
    # s radial the core leaves, the whole p and d shells) -- no
    # complement, every closure meter at roundoff
    mol, mf = vv_substrate.mol, vv_substrate.mf
    shells = (("3s", 1), ("2p", 3), ("3p", 3), ("3d", 5))
    space = window_from_shells(mol, mf, shells, core, SECTOR).space
    assert space.ncas == mol.nao - 2
    assert space.virtual.shape == (mol.nao, 0)
    assert space.certify(mf) < 1e-12
    cl = space.closure(mol)
    assert max(cl["lz"], cl["lperp"]) < 1e-12


def test_a_wrong_declared_width_is_refused(vv_substrate, core):
    with pytest.raises(ValueError, match="found 3 AOs, expected 4"):
        window_from_shells(vv_substrate.mol, vv_substrate.mf, (("2p", 4),),
                           core, SECTOR)


def test_the_matrix_a_space_carries_cannot_be_written(vv_substrate, core):
    space = window_from_shells(vv_substrate.mol, vv_substrate.mf, (("2p", 3),),
                               core, SECTOR).space
    with pytest.raises(ValueError, match="read-only"):
        space.mo[0, 0] = 1.0


def test_a_broken_matrix_or_partition_is_refused(vv_substrate, core):
    space = window_from_shells(vv_substrate.mol, vv_substrate.mf, (("2p", 3),),
                               core, SECTOR).space
    mo = np.array(space.mo)
    mo[:, 0] *= 1.1
    with pytest.raises(ValueError, match="not S-orthonormal"):
        ActiveSpace(mo, 2, 3, SECTOR).certify(vv_substrate.mf)
    with pytest.raises(ValueError, match="accounts for .* electrons"):
        ActiveSpace(np.array(space.mo), 3, 3, SECTOR).certify(vv_substrate.mf)


def test_on_keeps_the_partition_on_another_orbital_set(vv_substrate, core):
    space = window_from_shells(vv_substrate.mol, vv_substrate.mf, (("2p", 3),),
                               core, SECTOR).space
    other = space.on(space.mo * np.array([1.0, -1.0] + [1.0] * 12),
                     vv_substrate.mf)
    assert (other.ncore, other.ncas, other.sector) == (2, 3, SECTOR)
    assert other.certify(vv_substrate.mf) < 1e-13
    with pytest.raises(ValueError, match="read-only"):
        other.mo[0, 0] = 1.0


def test_orthonormalize_repairs_a_noisy_block_and_keeps_the_core(vv_substrate,
                                                                 core):
    # the symmetry-adapted optimizer's defect, reproduced: one block
    # (the virtual one) returns orthonormal only to ~1e-3 here
    mol, mf = vv_substrate.mol, vv_substrate.mf
    s = mf.get_ovlp()
    space = window_from_shells(mol, mf, (("2p", 3),), core, SECTOR).space
    rng = np.random.default_rng(3)
    noisy = np.array(space.mo)
    virt = noisy[:, 5:]
    noise = rng.standard_normal((virt.shape[1],) * 2)
    noisy[:, 5:] = virt @ (np.eye(virt.shape[1]) + 1e-3 * (noise + noise.T))
    assert np.abs(noisy.T @ s @ noisy - np.eye(14)).max() > 1e-4
    fixed = orthonormalize(noisy, s, space.ncore, space.ncas)
    assert np.abs(fixed.T @ s @ fixed - np.eye(14)).max() < 1e-13
    # the clean earlier blocks are untouched, bitwise
    assert np.array_equal(fixed[:, :5], noisy[:, :5])
    # the virtual span is kept (the noise is a within-block rotation)
    p_in = noisy[:, 5:] @ np.linalg.inv(noisy[:, 5:].T @ s @ noisy[:, 5:]) @ noisy[:, 5:].T @ s
    p_out = fixed[:, 5:] @ fixed[:, 5:].T @ s
    assert np.abs(p_in - p_out).max() < 1e-12


def test_orthonormalize_projects_a_later_block_against_the_earlier_ones(
        vv_substrate, core):
    mol, mf = vv_substrate.mol, vv_substrate.mf
    s = mf.get_ovlp()
    space = window_from_shells(mol, mf, (("2p", 3),), core, SECTOR).space
    leaky = np.array(space.mo)
    leaky[:, 5] += 1e-3 * leaky[:, 0]            # an active column leans on the core
    fixed = orthonormalize(leaky, s, space.ncore, space.ncas)
    assert np.array_equal(fixed[:, :2], leaky[:, :2])             # the core first
    assert np.abs(fixed[:, :2].T @ s @ fixed[:, 5:]).max() < 1e-13
    assert np.abs(fixed.T @ s @ fixed - np.eye(14)).max() < 1e-13


# ---------------------------------------------------------- the diagnostics

def test_survival_norms_are_exact_on_constructed_columns(vv_substrate, core):
    s = vv_substrate.mf.get_ovlp()
    p = np.eye(vv_substrate.mol.nao)[:, select_shell_ao(vv_substrate.mol, "2p")]
    inside = core[:, 0] + 0.5 * core[:, 1]
    act = np.column_stack([p[:, 0], inside])
    norms = survival_norms(act, core, s)
    assert abs(norms[0] - 1.0) < 1e-12          # core-orthogonal by symmetry
    # a remainder norm is sqrt(diag - projection): its floor is the
    # square root of the cancellation's roundoff (observed 2.1e-08)
    assert norms[1] < 1e-7                      # inside the core's span


def test_dominant_labels_and_the_s_column(vv_substrate, core):
    space = window_from_shells(vv_substrate.mol, vv_substrate.mf, (("2p", 3),),
                               core, SECTOR).space
    assert dominant_labels(space.active, vv_substrate.mol) == ["2px", "2py", "2pz"]
    with pytest.raises(ValueError, match="s sector is 0 columns"):
        s_column(space.active, vv_substrate.mol)


def test_pair_mo_finds_the_closed_s_pair_outside_the_core(vv_substrate):
    # the frozen carbon reference: 1s, 2s closed; outside the 1-pair
    # core the only s-dominated occupied column is the 2s
    j, col = pair_mo(vv_substrate.mol, vv_substrate.mf, 1)
    assert j == 1
    assert np.abs(col - np.asarray(vv_substrate.mf.mo_coeff)[:, 1]).max() == 0.0
    with pytest.raises(ValueError, match="closed block has 2"):
        pair_mo(vv_substrate.mol, vv_substrate.mf, 3)


# ------------------------------------------------------- the case-level pieces

def test_core_pairs_follow_the_electron_count(vv_substrate):
    assert core_pairs(vv_substrate, (2, 0)) == 2
    assert core_pairs(vv_substrate, (1, 1)) == 2
    assert core_pairs(vv_substrate, (4, 0)) == 1
    with pytest.raises(ValueError, match="not a positive even count"):
        core_pairs(vv_substrate, (3, 0))
    with pytest.raises(ValueError, match="not a positive even count"):
        core_pairs(vv_substrate, (4, 2))


def test_visible_window_builds_on_the_purified_core(vv_substrate):
    built = visible_window(vv_substrate, (("2p", 3),), SECTOR)
    assert built.space.ncore == 2 and len(built.report) == 1
    assert built.space.certify(vv_substrate.mf) < 1e-13


# ------------------------------------------------------------ the lm sectors

def test_lm_labels_name_each_column_s_sector(vv_substrate, core):
    mol, mf = vv_substrate.mol, vv_substrate.mf
    s = mf.get_ovlp()
    space = window_from_shells(mol, mf, (("2p", 3),), core, SECTOR).space
    assert lm_labels(mol, s, space.active) == [(1, 0), (1, 1), (1, 2)]
    assert lm_labels(mol, s, core) == [(0, 0), (0, 0)]
    # two members in one column: no single sector carries it
    mixed = (space.active[:, :2] @ np.array([0.6, 0.8]))[:, None]
    assert lm_labels(mol, s, mixed) == [None]


def test_lm_basis_is_the_same_span_in_sector_pure_form(vv_substrate, core):
    mol, mf = vv_substrate.mol, vv_substrate.mf
    s = mf.get_ovlp()
    space = window_from_shells(mol, mf, (("2p", 3),), core, SECTOR).space
    mo, labels = lm_basis(vv_substrate, space)
    n = mol.nao_nr()
    assert mo.shape == (n, n)
    assert np.abs(mo.T @ s @ mo - np.eye(n)).max() < 1e-12   # observed 4e-16
    assert labels[:space.ncore] == [None] * space.ncore
    # the window, then the complement sector by sector: cc-pVDZ has one
    # band per l, so each sector keeps exactly one column outside
    # [core | window]
    assert labels[space.ncore:] == (
        [(1, 0), (1, 1), (1, 2)] + [(0, 0)]
        + [(1, m) for m in range(3)] + [(2, m) for m in range(5)])
    # the same span as the window's own matrix
    assert np.abs(mo @ mo.T @ s - space.mo @ space.mo.T @ s).max() < 1e-12
    # every complement column lies wholly in its sector
    sectors = lm_sectors(mol)
    for j in range(space.ncore + space.ncas, n):
        rows = sectors[labels[j]]
        assert abs(mo[rows, j] @ s[np.ix_(rows, rows)] @ mo[rows, j]
                   - 1.0) < 1e-12


def test_lm_basis_refuses_a_sector_mixed_active_column(vv_substrate, core):
    mol, mf = vv_substrate.mol, vv_substrate.mf
    space = window_from_shells(mol, mf, (("2p", 3),), core, SECTOR).space
    mixed = np.array(space.mo)
    mixed[:, space.ncore] = ((mixed[:, space.ncore]
                              + mixed[:, space.ncore + 1]) / np.sqrt(2.0))
    with pytest.raises(ValueError, match=r"column\(s\) \[0\] are not"):
        lm_basis(vv_substrate,
                 ActiveSpace(mixed, space.ncore, space.ncas, SECTOR))


def test_lm_basis_refuses_a_core_off_a_closed_span(vv_substrate, core):
    # the basis freezes the core: a core whose span is not
    # rotation-closed would split the term (a 2s column given a d
    # component)
    mol, mf = vv_substrate.mol, vv_substrate.mf
    d = next(i for i, lab in enumerate(mol.ao_labels())
             if lab.split()[-1].startswith("3d"))
    leaky = np.array(core)
    leaky[:, 1] += 0.05 * np.eye(mol.nao_nr())[:, d]
    leaky = lowdin(leaky, mf.get_ovlp())
    space = window_from_shells(mol, mf, (("2p", 3),), leaky, SECTOR).space
    with pytest.raises(ValueError, match="core block is not rotation-closed"):
        lm_basis(vv_substrate, space)


# ------------------------------------------- the tied radial and the metric check

from vv.windows import (_agrees_with_metric, l_by_metric,  # noqa: E402
                        tie_radials)


def test_an_m_untied_radial_rotation_breaks_closure_and_the_tie_restores_it(
        vv_substrate):
    # px's radial turned toward a virtual p partner alone: every column
    # stays in its (l, m) sector, the closure meters read it,
    # tie_radials measures it, and its projection closes the window
    mol, s = vv_substrate.mol, vv_substrate.mf.get_ovlp()
    space = visible_window(vv_substrate, (("2p", 3),), (2, 0)).space
    mo, labels = lm_basis(vv_substrate, space)
    a = space.ncore + [k for k, x in enumerate(labels[space.ncore:])
                       if x == (1, 0)][0]            # the active px
    j = [k for k, x in enumerate(labels)
         if k >= space.ncore + space.ncas and x == (1, 0)][0]   # a virtual partner
    mo = np.array(mo)
    c, sn = np.cos(0.2), np.sin(0.2)
    px = mo[:, a].copy()
    mo[:, a] = c * px + sn * mo[:, j]
    mo[:, j] = -sn * px + c * mo[:, j]
    win = ActiveSpace(mo, space.ncore, space.ncas, space.sector)
    assert max(win.closure(mol).values()) > 1e-3            # observed 4.0e-01
    lab = lm_labels(mol, s, win.active)
    assert lab == [(1, 0), (1, 1), (1, 2)]        # every column still l-pure
    tied, dev = tie_radials(mol, s, win.active, lab)
    assert dev > 1e-2                                      # observed 1.6e-01
    mo = np.array(mo)                # ActiveSpace froze the matrix it holds
    mo[:, space.ncore:space.ncore + space.ncas] = tied
    again = ActiveSpace(mo, space.ncore, space.ncas, space.sector)
    assert max(again.closure(mol).values()) < 1e-12
    assert tie_radials(mol, s, again.active, lab)[1] < 1e-12
    with pytest.raises(ValueError, match="not one per m"):
        tie_radials(mol, s, again.active[:, :2], lab[:2])


def test_the_label_selectors_cross_check_the_s_metric(vv_substrate):
    # a column whose largest raw coefficient sits on an s AO while most
    # of its S-weight lies in the d sector: the label says s, the metric
    # says d -- the selectors' cross-check refuses it
    mol, s = vv_substrate.mol, vv_substrate.mf.get_ovlp()
    rows = lm_sectors(mol)
    s_rows = rows[(0, 0)]
    col = np.zeros(mol.nao)
    col[s_rows[0]] = 1.0
    assert dominant_labels(col[:, None], mol)[0].endswith("s")
    assert l_by_metric(mol, col, s) == (0, pytest.approx(1.0, abs=1e-12))
    _agrees_with_metric(mol, col, 0, "the clean column")
    # the two most overlapping s shells set against each other: the raw
    # coefficients stay the largest, the s weight falls under the d one
    ss = s[np.ix_(s_rows, s_rows)].copy()
    np.fill_diagonal(ss, 0.0)
    i, j = np.unravel_index(np.argmax(np.abs(ss)), ss.shape)
    col[s_rows[i]], col[s_rows[j]] = 1.0, -np.sign(ss[i, j])
    col[rows[(2, 0)]] = 0.95
    assert dominant_labels(col[:, None], mol)[0].endswith("s")
    letter, weight = l_by_metric(mol, col, s)
    assert letter == 2 and weight > 0.85                 # observed 0.9025
    with pytest.raises(ValueError, match="label and the S-metric disagree"):
        _agrees_with_metric(mol, col, 0, "the synthetic column")


