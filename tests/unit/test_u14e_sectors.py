"""The 7s occupation sectors -- the experiment
(`scripts/u14e/u14e_sectors.py`), end to end on the frozen carbon
reference's [2s, 2p] window: a certified run's dump is read, every
component's law of N_2s is the ground term's, the joint law conserves
the electrons with Cov(N_2s, N_2p) = -Var(N_2s), the s column is
checked against the reference's closed s pair, a store beside the dumps
that does not validate is refused, a window without an active s column
is reported as such."""

import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

import u14e_correlation as read
import u14e_sectors as sectors_read
from vv.cases import visible_window
from vv.routes import _cold

pytestmark = pytest.mark.fast

# the 3P ground term's law of N_2s in the OPTIMIZED [2s, 2p] window (measured:
# the frozen as-built window reads 0.034062 / 0 / 0.965938; the optimizer
# relaxes the AO columns radially, 0.60 Eh lower, S-overlap 0.92..0.94)
P_2S = (0.022066, 0.0, 0.977934)


def _declare(m, sub, space):
    """The read declared on the carbon [2s, 2p] window: one state."""
    m.setattr(read, "TERMS", {"3P": ("3P of 2s^2 2p^2 (even)", (2.0, 2.0, 1.0), 3)})
    m.setattr(read, "STATES", {"3P@val": (lambda _sub: space, "3P", 1)})
    m.setattr(read, "COMPARISONS", ())
    m.setattr(read, "SHOWN_WINDOW", "3P@val")


def _meta(identity):
    return {"schema": read.SCHEMA, "when": "t", "pyscf": "x",
            "hashes": identity.hashes, "input_fingerprint": "f",
            "run_digest": "d", "code_digest": "c"}


@pytest.fixture(scope="module")
def sp_window(vv_substrate):
    """The family's pure [2s, 2p] window in the (3, 1) sector."""
    return visible_window(vv_substrate, (("2s", 1), ("2p", 3)), (3, 1)).space


@pytest.fixture(scope="module")
def certified(vv_substrate, sp_window, tmp_path_factory):
    """A certified carbon run on the [2s, 2p] window, published under a
    prefix of a temporary directory: solve -> gate -> dump -> store."""
    prefix = tmp_path_factory.mktemp("sectors") / "carbon"
    identity = read.Identity(float(vv_substrate.mf.e_tot),
                             {rel: "h" for rel in read.HASHED}, "f", "d", "c")
    with pytest.MonkeyPatch.context() as m:
        _declare(m, vv_substrate, sp_window)
        run = read.solve(vv_substrate, "3P@val", identity, prefix)
        levels = read.frozen_levels(vv_substrate, run, identity)
        records = [read.record(identity, r) for r in [run] + levels]
        read.write_store(read.output_paths(["3P@val"], prefix),
                         _meta(identity), records)
    yield SimpleNamespace(prefix=prefix, sub=vv_substrate)


@pytest.fixture
def declared(monkeypatch, vv_substrate, sp_window):
    """The read's declaration for the calls under test, on the carbon
    substrate (the loader would otherwise fetch the uranium rung)."""
    _declare(monkeypatch, vv_substrate, sp_window)
    monkeypatch.setattr(read.Substrate, "load", lambda: vv_substrate)


def _read(certified, *args):
    assert sectors_read.main(["--output-prefix", str(certified.prefix), *args]) == 0
    return json.loads(Path(f"{certified.prefix}.sectors.json").read_text())["states"]


def test_what_was_dumped_is_what_was_solved(certified, declared, vv_substrate, sp_window):
    # orbitals and CI vectors come back exactly as they went in: the
    # inconsistent pair that once mispriced six table rows cannot arise
    with pytest.MonkeyPatch.context() as m:
        _declare(m, vv_substrate, sp_window)
        identity = read.Identity(float(vv_substrate.mf.e_tot),
                                 {rel: "h" for rel in read.HASHED}, "f", "d", "c")
        sol = read.radial_sa(vv_substrate, sp_window, (2.0, 2.0, 1.0), 3,
                             level=0, spin=1, strict=False, tie=True)
        import tempfile
        with tempfile.TemporaryDirectory(dir=".") as d:
            read.dump("3P@val", sol, d + "/x")
            loaded, _conv = read.load_review("3P@val", vv_substrate, d + "/x")
        assert max(float(np.abs(a.mo_coeff - b.mo_coeff).max())
                   for a, b in zip(sol.states, loaded)) == 0.0    # observed 0.0
        assert all(np.array_equal(a.ci, b.ci) for a, b in zip(sol.states, loaded))


def test_every_component_carries_the_term_s_law_of_n_2s(certified, declared):
    (state,) = _read(certified)
    assert state["components"] == 3 and state["term"] == "3P"
    assert state["p_term"] == pytest.approx(P_2S, abs=2e-6)
    # the components' spread is the readout's precision, first order in
    # its eigenvector residual (6.1e-09) over the level gap -- not a
    # physical quantity; observed 1.65e-09 under 8 threads, 3.2e-08 under 16
    assert state["p_spread"] < 1e-6
    assert state["deviation"] < 1e-12                      # the constructions
    assert state["n_s"] == pytest.approx(state["p_term"][1] + 2 * state["p_term"][2])


def test_the_joint_law_conserves_the_electrons(certified, declared):
    (state,) = _read(certified)
    assert sum(state["joint"].values()) == pytest.approx(1.0, abs=1e-12)
    assert all(sum(int(x) for x in k.split()) == 4 for k in state["joint"])
    assert state["joint"]["2 2"] == pytest.approx(P_2S[2], abs=2e-6)
    assert state["joint"]["0 4"] == pytest.approx(P_2S[0], abs=2e-6)
    assert sum(state["shell_mean"]) == pytest.approx(4.0)


def test_in_the_two_shell_window_the_covariance_is_minus_the_variance(certified, declared):
    (state,) = _read(certified)
    var, cov = state["shell_cov"][0][0], state["shell_cov"][0][1]
    assert var == pytest.approx(state["var_s"], abs=1e-12)
    assert cov == pytest.approx(-var, abs=1e-12)
    # p1 = 0 exactly (parity): N_2s is a scaled Bernoulli, Var = 4 p0 p2
    assert state["p_term"][1] < 1e-12
    assert var == pytest.approx(4 * state["p_term"][0] * state["p_term"][2], abs=1e-12)


def test_the_s_column_is_checked_against_the_reference_s_closed_s_pair(certified, declared):
    (state,) = _read(certified)
    assert state["s_column"] == 0
    assert state["s_pair"]["overlap"] > 0.9                # the pure 2s column against the ROHF's 2s
    assert state["s_pair"]["pair_s_weight"] > 0.99


def test_the_report_states_the_law(certified, declared):
    _read(certified)
    text = Path(f"{certified.prefix}.sectors.md").read_text()
    assert "| 2 | 2 | 0.977934 |" in text and "| 0 | 4 | 0.022066 |" in text
    assert "max(0, ⟨N_7s⟩ − 1) ≤ p2 ≤ ⟨N_7s⟩ / 2" in text


def test_a_store_beside_the_dumps_that_does_not_validate_is_refused(certified, declared, tmp_path):
    store = json.loads(Path(f"{certified.prefix}.json").read_text())
    store["records"][0]["certificates"]["level"] = None
    stem = tmp_path / "uncertified"
    Path(f"{stem}.json").write_text(json.dumps(store))
    with pytest.raises(ValueError, match="refused"):
        sectors_read.main(["--output-prefix", str(stem)])
    assert not Path(f"{stem}.sectors.md").exists()


def test_a_state_the_store_does_not_certify_is_refused(certified, declared):
    with pytest.raises(SystemExit):                       # argparse: not a declared state
        sectors_read.main(["--output-prefix", str(certified.prefix),
                           "--states", "3P@val/3P"])


def test_the_store_s_population_anchors_root_0(certified, declared):
    # electrons_per_l is PySCF's 1-RDM traced over the s AO rows -- a
    # construction independent of the determinant count
    (state,) = _read(certified)
    stored = json.loads(Path(f"{certified.prefix}.json").read_text())["records"][0]["electrons_per_l"]["0"]
    assert state["n_s_stored"] == stored
    assert abs(state["n_s_deviation"]) < 1e-10


def test_a_store_population_that_disagrees_with_root_0_is_refused(certified, declared):
    with pytest.raises(ValueError, match="misses the store's s population"):
        sectors_read.state_sectors(certified.sub, "3P@val", certified.prefix, n_stored=1.25)


def test_a_law_outside_the_bound_its_mean_allows_is_refused(certified, declared, monkeypatch):
    # a normalized non-negative law always obeys the bound; an
    # over-normalized one (a broken construction) does not
    law = {"p": np.array([0.2, 1.0, 0.1]), "n": 1.2, "var": 0.0, "deviation": 0.0}
    monkeypatch.setattr(sectors_read.sectors, "orbital_sectors", lambda *a, **k: law)
    with pytest.raises(ValueError, match="outside the bound the mean allows"):
        sectors_read.state_sectors(certified.sub, "3P@val", certified.prefix)


def test_a_window_without_an_active_s_column_is_reported_as_such(vv_substrate, declared, tmp_path):
    # the 2p^2 window: the s pair is in the frozen core, P(s^2) = 1 by construction
    space = visible_window(vv_substrate, (("2p", 3),), (1, 1)).space
    states, _meters = _cold(vv_substrate, space, space.mo, 9)
    read.dump("3P@val", SimpleNamespace(states=states[:3], conv="solved"), tmp_path / "p")
    state = sectors_read.state_sectors(vv_substrate, "3P@val", tmp_path / "p")
    assert state["active_s"] is None and 0 not in state["l_of_column"]
    assert "the pair sits in the frozen core" in sectors_read.report([state], _meta(
        read.Identity(0.0, {}, "f", "d", "c")))
