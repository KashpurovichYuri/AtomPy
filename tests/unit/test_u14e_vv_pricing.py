"""Distinguish orbital populations from globally sorted occupations."""
import numpy as np
import pytest
from pyscf import fci
from vv.pricing import orbital_populations, occupations

pytestmark = pytest.mark.fast


class _State:
    def __init__(self, ci):
        self.ci = ci
        self.ncas = 2
        self.nelecas = (1, 1)


def test_orbital_populations_are_not_sorted_natural_occupations():
    # Both electrons occupy the *second* orbital in the active-MO basis.
    ci = np.zeros((2, 2))
    ci[1, 1] = 1.0
    st = _State(ci)
    np.testing.assert_allclose(orbital_populations(st), [0, 2])
    np.testing.assert_allclose(occupations(st), [2, 0])
    assert orbital_populations(st).sum() == sum(st.nelecas)
    np.testing.assert_allclose(np.diag(fci.direct_spin1.make_rdm1(
        ci, st.ncas, st.nelecas)), [0, 2])
