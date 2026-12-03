"""The occupation sectors of a CI expansion: how many electrons sit in
one orbital, and how the electrons are distributed over the shells --
read off the determinants, not off a mean.

THE QUESTION.  A spin-summed 1-RDM gives a MEAN occupation ``n`` of a
spatial orbital; with ``n = p1 + 2 p2`` that leaves its
double-occupation probability anywhere in ``max(0, n - 1) <= p2 <=
n / 2``.  The CI amplitudes settle it: ``p_k`` is the squared norm of
the determinants holding ``k`` electrons in the orbital.  The same
amplitudes give the JOINT law of the electron numbers over the angular
momenta -- a statement invariant under any rotation within a shell
when every active column lies in one (l, m) sector, because a shell's
number operator is the projector onto that subspace.

THE CONSTRUCTIONS, mutually independent:
  - the COUNT (:func:`column_counts`): over atomterm's explicit
    determinants, the squared amplitudes summed by occupation -- the CI
    vector taken there through the order bridge
    (:func:`atomterm.operators.ci_in_detbasis_order`);
  - the OPERATOR (:func:`number_moments`): the orbital's number
    operator -- the projector onto its two spin-orbitals -- applied
    matrix-free; ``<N>`` and ``<N^2> = || N psi ||^2`` (N Hermitian)
    give the sectors through :func:`sectors_from_moments`;
  - PySCF's OWN (:func:`pyscf_counts`, :func:`rdm_sectors`): its
    determinant strings and its CI order, no bridge; and its
    spin-resolved reduced density matrices, where ``p2`` is the
    alpha-beta block's diagonal element.
:func:`orbital_sectors` reconciles them and refuses a disagreement.

Notes
-----
PySCF's reduced-density kernels (2.13.1) misread a COMPLEX CI vector,
even one of real entries: the ``s^1 a^1`` state's ``<n_s>`` reads 0.5
from a complex-typed array and 1.0 from the real one.  The RDM anchor
is therefore taken on real vectors alone (:func:`rdm_sectors` refuses
a complex one); the count and the operator are exact for complex
amplitudes.

Layering
--------
:func:`shell_of_columns` names each active column's angular momentum;
:func:`column_counts`, :func:`pyscf_counts`, :func:`number_moments`
and :func:`rdm_sectors` are the constructions; :func:`orbital_sectors`
reconciles them; :func:`shell_distribution` and :func:`shell_moments`
are the joint law and its moments.
"""

import numpy as np
from pyscf.fci import cistring, direct_spin1

from atomterm.detbasis import determinant_basis, operator_apply
from atomterm.operators import ci_in_detbasis_order

from vv.windows import lm_labels

__all__ = ["shell_of_columns", "column_counts", "pyscf_counts",
           "number_moments", "rdm_sectors", "sectors_from_moments",
           "orbital_sectors", "shell_distribution", "shell_moments"]


# ------------------------------------------------------------- the vocabulary

def shell_of_columns(mol, s, active) -> list:
    """Each active column's angular momentum ``l``: the column lies in
    one (l, m) sector of the basis (:func:`vv.windows.lm_labels`).

    Parameters
    ----------
    mol : the molecule.
    s : the AO overlap.
    active : (nao, ncas) the active columns.

    Returns
    -------
    ``l`` per column.

    Raises
    ------
    ValueError : a column lies outside one sector -- the shell sectors
        are not sharp, and no shell occupation can be read.
    """
    labels = lm_labels(mol, s, active)
    mixed = [k for k, lab in enumerate(labels) if lab is None]
    if mixed:
        raise ValueError(f"active column(s) {mixed} lie outside one "
                         f"(l, m) sector: no sharp shell occupation")
    return [lab[0] for lab in labels]


# ------------------------------------------------------------ the constructions

def column_counts(dets, ci, j: int, norb: int) -> np.ndarray:
    """``(p0, p1, p2)`` of active orbital ``j``: the squared amplitudes
    of the determinants summed by how many of the orbital's two
    spin-orbitals (``j`` alpha, ``j + norb`` beta) a determinant
    occupies.

    Parameters
    ----------
    dets : atomterm's determinants (:func:`determinant_basis`).
    ci : the CI vector in the determinants' order (any dtype).
    j : the orbital's column.
    norb : the active orbitals' count.

    Returns
    -------
    The three probabilities, in order.
    """
    n = np.array([(j in d) + (j + norb in d) for d in dets])
    w = np.abs(np.asarray(ci).ravel()) ** 2
    return np.array([w[n == k].sum() for k in range(3)])


def pyscf_counts(ci, norb: int, nelecas, j: int) -> np.ndarray:
    """``(p0, p1, p2)`` of active orbital ``j`` over PySCF's own
    determinant strings and its own CI order -- no bridge.

    Parameters
    ----------
    ci : the CI vector, PySCF shape ``(n_alpha_strings, n_beta_strings)``.
    norb : the active orbitals' count.
    nelecas : ``(na, nb)``.
    j : the orbital's column (its bit in each string).

    Returns
    -------
    The three probabilities, in order.
    """
    na, nb = nelecas
    ma = ((cistring.make_strings(range(norb), na) >> j) & 1).astype(int)
    mb = ((cistring.make_strings(range(norb), nb) >> j) & 1).astype(int)
    c = np.abs(np.asarray(ci).reshape(len(ma), len(mb))) ** 2
    both = np.einsum("i,j,ij->", ma, mb, c)
    only_a = np.einsum("i,j,ij->", ma, 1 - mb, c)
    only_b = np.einsum("i,j,ij->", 1 - ma, mb, c)
    return np.array([1.0 - both - only_a - only_b, only_a + only_b, both])


def sectors_from_moments(n, n2) -> np.ndarray:
    """``(p0, p1, p2)`` of a variable taking 0, 1 or 2 from its first
    two moments: ``p2 = (<N^2> - <N>) / 2`` (``N^2 = N + 2 n_a n_b``),
    ``p1 = <N> - 2 p2``, ``p0 = 1 - <N> + p2``.

    Parameters
    ----------
    n, n2 : ``<N>`` and ``<N^2>``.
    """
    p2 = (n2 - n) / 2.0
    return np.array([1.0 - n + p2, n - 2.0 * p2, p2])


def number_moments(dets, ci, j: int, norb: int) -> tuple:
    """``(<N>, <N^2>)`` of the orbital's number operator: the projector
    onto its two spin-orbitals as a one-body matrix, applied
    matrix-free (:func:`atomterm.detbasis.operator_apply`);
    ``<N^2> = || N psi ||^2``, the operator being Hermitian.

    Parameters
    ----------
    dets : atomterm's determinants.
    ci : the CI vector in the determinants' order.
    j : the orbital's column.
    norb : the active orbitals' count.

    Returns
    -------
    ``(<N>, <N^2>)``.
    """
    h = np.zeros((2 * norb, 2 * norb))
    h[j, j] = h[j + norb, j + norb] = 1.0
    v = np.asarray(ci).ravel()
    n_v = operator_apply(dets, one_body=h)(v)
    return float(np.real(np.vdot(v, n_v))), float(np.real(np.vdot(n_v, n_v)))


def rdm_sectors(ci, norb: int, nelecas, j: int) -> np.ndarray:
    """``(p0, p1, p2)`` of active orbital ``j`` from PySCF's
    spin-resolved reduced density matrices: ``p2`` is the alpha-beta
    block's diagonal element (``<n_alpha n_beta>``), ``<N>`` the
    spin-resolved 1-RDMs' -- the external anchor of the other
    constructions' conventions.

    Parameters
    ----------
    ci : a REAL CI vector, PySCF shape.
    norb : the active orbitals' count.
    nelecas : ``(na, nb)``.
    j : the orbital's column.

    Returns
    -------
    The three probabilities, in order.

    Raises
    ------
    ValueError : the vector is complex (Notes).
    """
    if np.iscomplexobj(ci):
        raise ValueError("PySCF's reduced-density kernels misread a complex "
                         "CI vector (observed: <n> = 0.5 for 1.0) -- the "
                         "anchor is taken on real vectors only")
    (d1a, d1b), (_aa, d2ab, _bb) = direct_spin1.FCISolver(None).make_rdm12s(
        np.asarray(ci), norb, nelecas, reorder=True)
    n, p2 = float(d1a[j, j] + d1b[j, j]), float(d2ab[j, j, j, j])
    return np.array([1.0 - n + p2, n - 2.0 * p2, p2])


def orbital_sectors(dets, ci, j: int, norb: int, nelecas, tol: float = 1e-9) -> dict:
    """The sectors of active orbital ``j``, the independent constructions
    reconciled: the count over atomterm's determinants (the CI vector
    bridged), the number operator's moments, PySCF's own strings -- and
    its reduced density matrices where the vector is real.

    Parameters
    ----------
    dets : atomterm's determinants of the sector.
    ci : the CI vector in PySCF's order and shape.
    j : the orbital's column.
    norb : the active orbitals' count.
    nelecas : ``(na, nb)``.
    tol : the largest disagreement tolerated, per probability.

    Returns
    -------
    ``{"p": (p0, p1, p2), "count", "operator", "pyscf", "rdm" (None for
    a complex vector), "n": <N>, "var": <N^2> - <N>^2, "deviation"}``.

    Raises
    ------
    ValueError : two constructions disagree beyond ``tol``.
    """
    na, nb = nelecas
    w = ci_in_detbasis_order(np.asarray(ci), norb, na, nb)
    n, n2 = number_moments(dets, w, j, norb)
    readings = {"count": column_counts(dets, w, j, norb),
                "operator": sectors_from_moments(n, n2),
                "pyscf": pyscf_counts(ci, norb, nelecas, j)}
    if not np.iscomplexobj(ci):
        readings["rdm"] = rdm_sectors(ci, norb, nelecas, j)
    deviation = max(float(np.abs(a - b).max())
                    for a in readings.values() for b in readings.values())
    if not deviation <= tol:
        raise ValueError(f"the sector constructions disagree by {deviation:.2e} "
                         f"(tolerance {tol:g}): " + "; ".join(
                             f"{k} {np.round(v, 6)}" for k, v in readings.items()))
    return {"p": readings["count"], **readings, "rdm": readings.get("rdm"),
            "n": n, "var": n2 - n * n, "deviation": deviation}


# ---------------------------------------------------------------- the joint law

def shell_distribution(dets, ci, ls, norb: int) -> dict:
    """The joint law of the electrons over the columns' angular
    momenta: ``{n per shell: probability}``, the shells in ascending
    ``l`` -- invariant under any rotation within a shell when the
    columns are l-pure (:func:`shell_of_columns`).

    Parameters
    ----------
    dets : atomterm's determinants.
    ci : the CI vector in the determinants' order.
    ls : each active column's angular momentum.
    norb : the active orbitals' count.

    Returns
    -------
    ``{(n_l1, n_l2, ...): probability}`` over the determinants' sectors.
    """
    shells = sorted(set(ls))
    out = {}
    for det, w in zip(dets, np.abs(np.asarray(ci).ravel()) ** 2):
        key = tuple(sum(1 for p in det if ls[p % norb] == l) for l in shells)
        out[key] = out.get(key, 0.0) + float(w)
    return out


def shell_moments(dist: dict) -> tuple:
    """The mean electron numbers and their covariance over a joint law.

    Parameters
    ----------
    dist : :func:`shell_distribution`'s law.

    Returns
    -------
    ``(mean, cov)`` -- a vector per shell and its covariance matrix.
    """
    keys = sorted(dist)
    n = np.array(keys, dtype=float)
    p = np.array([dist[k] for k in keys]) / sum(dist.values())
    mean = p @ n
    cov = (n - mean).T @ ((n - mean) * p[:, None])
    return mean, cov
