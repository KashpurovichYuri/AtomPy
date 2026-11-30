"""Pure selection-policy regressions for the U14e variant screen."""
import pytest
from u14e_vv_variants import _rankable

pytestmark = pytest.mark.fast


def test_unconverged_variant_is_not_a_size_minimum():
    row = {"conv": "2.1e-05/50*", "e_sa": -50.43,
           "dev": 1e-7, "nf": 3.0, "nd": 1.0}
    assert not _rankable(row)
    row["conv"] = "1.0e-09/9"
    assert _rankable(row)


def test_nonfinite_energy_is_not_rankable():
    row = {"conv": "1.0e-09/9", "e_sa": float("nan"),
           "dev": 1e-7, "nf": 3.0, "nd": 1.0}
    assert not _rankable(row)
