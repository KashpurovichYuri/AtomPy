"""The analysis meters: <<L^2>> and <<S^2>> of CI roots in one orbital
set, their PURITY (the operators' variances), and -- on an l-pure
block -- the parity.

atomterm's angular operators through the matrix-free application;
a CI vector enters in PySCF's order and leaves through the CI-order
bridge.  The one piece of atomterm analysis the routes keep -- the
construction is double-certified in ``angular.py``; the meters are
the terms' identity, not part of what is under test.

THE PURITY READING.  An expectation can read L(L+1) for a MIXTURE
(a weighted mean of neighbouring L(L+1) values hits it exactly); the
VARIANCE cannot: ``<<O^2>> - <<O>>^2`` is 0 for an eigenstate of O
and positive for anything else.  ``[H, L^2] = [H, S^2] = 0``, so a
converged root of a closed window carries both variances at the
solver's precision -- the meters' own form of the term identity.

THE PARITY READING.  On an l-pure block the many-body parity is
DIAGONAL in the determinant basis: the product over the occupied
columns of ``(-1)^l`` (``operators.parity_operator``'s exterior power
is diagonal there -- its carbon twin is this rule).  A block with a
column outside one (l, m) sector has no sharp parity; the meter is
built only when the caller declares every column's l.

Layering
--------
:class:`Meters` -- the meters on ONE active block.
"""

import numpy as np

from atomterm.detbasis import determinant_basis, operator_apply
from atomterm.operators import (ci_in_detbasis_order, l2_operator_parts,
                                s2_operator_parts)


class Meters:
    """The meters on ONE active block: <<L^2>> reads the block's AO
    columns, <<S^2>> is orbital-free, the parity reads the columns'
    angular momenta.

    Parameters
    ----------
    mol : the molecule (the L^2 AO matrices read its basis).
    active : (nao, ncas) the block's S-orthonormal columns -- the
        orbitals the CI vectors were solved in.
    sector : (na, nb) the active electrons.
    ls : sequence of int, optional
        Each active column's angular momentum ``l`` -- arms the parity
        meter (:meth:`parity`); default: no parity on this block.
    """

    def __init__(self, mol, active, sector, ls=None):
        norb = active.shape[1]
        dets = determinant_basis(norb, *sector)
        self._apply = {
            "l2": operator_apply(dets, *l2_operator_parts(mol, active)),
            "s2": operator_apply(dets, *s2_operator_parts(norb)),
        }
        self._order = (norb, *sector)
        self._parity = None
        if ls is not None:
            if len(ls) != norb:
                raise ValueError(
                    f"{len(ls)} angular momenta for {norb} active columns")
            # the product of the occupied columns' (-1)^l, per determinant
            # (a beta spin-orbital j >= norb is the column j - norb)
            self._parity = np.array(
                [np.prod([(-1) ** int(ls[j % norb]) for j in det])
                 for det in dets], dtype=float)

    def of(self, ci) -> tuple[float, float]:
        """(<<L^2>>, <<S^2>>) of one CI root (PySCF order, any shape)."""
        w = ci_in_detbasis_order(np.asarray(ci).ravel(), *self._order)
        return (float(np.real(w @ self._apply["l2"](w))),
                float(np.real(w @ self._apply["s2"](w))))

    def parity(self, ci) -> float:
        """<<parity>> of one CI root on the l-pure block (+-1 for an
        eigenstate of it).

        Raises
        ------
        ValueError : the meters were built without the columns' l.
        """
        if self._parity is None:
            raise ValueError(
                "the meters carry no parity: the block's column l's "
                "were not given")
        w = ci_in_detbasis_order(np.asarray(ci).ravel(), *self._order)
        return float(np.real(w @ (self._parity * w)))

    def purity(self, ci) -> tuple[float, float]:
        """(var L^2, var S^2) of one CI root -- exactly 0 for a pure
        component of a term in a closed window (THE PURITY READING);
        clipped at 0 against the round-off of ``<<O^2>> - <<O>>^2``."""
        w = ci_in_detbasis_order(np.asarray(ci).ravel(), *self._order)
        w = w / np.linalg.norm(w)
        out = []
        for key in ("l2", "s2"):
            ow = self._apply[key](w)
            mean = float(np.real(w.conj() @ ow))
            out.append(max(float(np.real(np.vdot(ow, ow))) - mean ** 2, 0.0))
        return tuple(out)
