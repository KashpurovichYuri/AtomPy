"""The term-resolved correlation read's instrument
(`scripts/u14e/u14e_correlation.py`).  THE TERM GATE certifies a held
term with its readings and refuses a switched root, a root of the right
(L^2, S^2) but the wrong parity, an incomplete or a split level, an
unclosed window, an unconverged readout and a cycle-capped run; a state
is dumped only once certified.  THE STORE: the canonical files are the
full campaign's (a subset names its prefix, refused before any
calculation); a store is published only when every record is certified
and of one policy and provenance; a published store renders the same
from memory and from its file.  THE COMPARISONS: no delta joins records
of different provenance, and the readout conventions are kept apart.
THE ARCHIVED STORE still renders, every number kept and named.  THE
PROVENANCE: the input fingerprint is the archived run hash's recipe; the
run digest separates code and settings (solutions on the frozen carbon
reference, ``tests/carbon_reference.py``; records from the committed
store)."""

import copy
import hashlib
import json
from dataclasses import replace
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pytest

import u14e_correlation as uc
from vv.channels import Channel, channel_block, virtual_spectrum
from vv.routes import State, radial_sa
from vv.windows import window_with_channels

import vv.routes as routes

pytestmark = pytest.mark.fast

ROOT = Path(__file__).resolve().parents[2]
ARCHIVE = json.loads((ROOT / "scripts/u14e/term_correlation.json").read_text())
OWN = ("5Lo@4-12m", "5Lo@6-13", "7Mo@6-13", "5Le@6-13")

# the frozen carbon reference's 2p^2 window: (<L^2>, <S^2>, parity), components
D_EVEN = (6.0, 0.0, 1.0)     # 1D, held over the 3P ground by its spin
P_EVEN = (2.0, 2.0, 1.0)     # 3P, the window's ground
CARBON_TERMS = {
    "1D": ("1D of 2p^2 (even)", D_EVEN, 5),
    "3P": ("3P of 2p^2 (even)", P_EVEN, 3),
    "1S": ("1S of 2p^2 (even)", (0.0, 0.0, 1.0), 1),
}


@pytest.fixture(scope="module")
def window(vv_substrate):
    """The 2p^2 window in the (1, 1) sector: 3P (3 roots), 1D (5), 1S (1)."""
    return uc.ladder.visible_window(vv_substrate, (("2p", 3),), (1, 1)).space


@pytest.fixture(scope="module")
def held(vv_substrate, window):
    """The 1D term solved the way the read solves: the excited form
    (nothing refused), m-tied, the spin held."""
    return radial_sa(vv_substrate, window, D_EVEN, nroots=5, spin=0,
                     strict=False, tie=True)


@pytest.fixture(scope="module")
def d_window(vv_substrate):
    """The 2p window with the reference's d virtuals beside it."""
    cols = tuple(r["index"] for r in virtual_spectrum(vv_substrate, below=3.0)
                 if r["l"] == "d")
    built = uc.ladder.visible_window(vv_substrate, (("2p", 3),), (2, 0))
    return window_with_channels(
        vv_substrate, built,
        [channel_block(vv_substrate, Channel("3d", cols, ("3d",), tail=0.5))]).space


@pytest.fixture
def carbon_terms(monkeypatch):
    """The declared terms, read on the frozen carbon reference."""
    monkeypatch.setattr(uc, "TERMS", CARBON_TERMS)


@pytest.fixture
def read_on_carbon(monkeypatch, tmp_path, window, vv_substrate):
    """The read's globals, on the carbon window: one state declared
    (``1D@2p``), its rungs under ``tmp_path``, no comparisons."""
    monkeypatch.setattr(uc, "TERMS", CARBON_TERMS)
    monkeypatch.setattr(uc, "STATES",
                        {"1D@2p": ("2p", lambda sub: window, "1D", 0)})
    monkeypatch.setattr(uc, "COMPARISONS", ())
    monkeypatch.setattr(uc, "SHOWN_WINDOW", "1D@2p")
    monkeypatch.setattr(uc, "RUNGS", tmp_path / "rungs")
    monkeypatch.setattr(uc, "E_ROHF", float(vv_substrate.mf.e_tot))
    monkeypatch.setattr(uc, "HASHES", {rel: "h" for rel in uc.HASHED})
    monkeypatch.setattr(uc, "TIE", True)


# ------------------------------------------------------------- the term gate

def test_the_held_term_is_certified_with_its_readings(held, carbon_terms):
    # the route's excited form refused nothing (the triplet below is
    # disclosed, not refused); the gate meters the tracked roots itself
    # and finds the declared term, component by component
    assert held.certificate["foreign_below"][0] == 3
    c = uc.require_certified_term(held, D_EVEN, 5)
    assert c["components"] == 5 and c["level_tracked"] == 0
    assert max(abs(6.0 - x) for x in c["l2"]) < 1e-9            # observed 1.5e-14
    assert max(abs(x) for x in c["s2"]) < 1e-9                  # observed 2.4e-29
    assert min(c["parity"]) > 1.0 - 1e-9                        # observed 1 - 1.1e-16
    assert c["purity"][0] < 1e-10 and c["purity"][1] < 1e-10    # observed (0.0, 4.9e-29)
    assert c["closure"] < 1e-12                                 # observed 7.5e-16
    assert c["eigvec"] < 1e-7                                   # observed 7.7e-16
    assert c["spread_meh"] < 1e-9                               # observed 0.0
    assert uc.refusals({"state": "1D@2p", "term": "1D", "conv": held.conv,
                        "certificates": c}) == []


def test_a_switched_root_is_refused(held, carbon_terms, vv_substrate, window):
    # a 3P root where the term's fifth component should be: the gate
    # meters the roots it is given, whatever the route reported
    states, _meters = routes._cold(vv_substrate, window, window.mo, 9)
    switched = replace(held, states=held.states[:4] + (states[0],))
    with pytest.raises(ValueError, match=r"not certified as the declared term.*S\^2 reads"):
        uc.require_certified_term(switched, D_EVEN, 5)


def test_a_root_of_the_right_ls_but_the_wrong_parity_is_refused(
        vv_substrate, d_window, carbon_terms):
    # (L^2, S^2) alone conflate two 3P terms of this window: the one
    # of 2p^2 (even) and the one of p^1 d^1 (odd); only the parity key
    # tells the switched root apart
    sol = radial_sa(vv_substrate, d_window, P_EVEN, nroots=3, strict=False)
    assert uc.require_certified_term(sol, P_EVEN, 3)["parity"][0] > 1.0 - 1e-9
    st0 = sol.states[0]
    space = uc.ActiveSpace(st0.mo_coeff, st0.ncore, st0.ncas, st0.nelecas)
    states, meters = routes._cold(vv_substrate, space, space.mo, 28, parity=True)
    odd = next(k for k, m in enumerate(meters)
               if abs(m[0] - 2.0) < routes.SEED_DEV
               and abs(m[1] - 2.0) < routes.SEED_DEV and m[2] < 0.0)
    switched = replace(sol, states=(sol.states[0], sol.states[1], states[odd]))
    with pytest.raises(ValueError, match="parity reads.*the term's key 1") as err:
        uc.require_certified_term(switched, P_EVEN, 3)
    # the (L^2, S^2) clauses alone let this root through
    assert "L^2 reads" not in str(err.value) and "S^2 reads" not in str(err.value)


def test_an_incomplete_term_is_refused(held, carbon_terms):
    with pytest.raises(ValueError, match="4 components; the term has 5"):
        uc.require_certified_term(replace(held, states=held.states[:4]), D_EVEN, 5)
    with pytest.raises(ValueError, match="no declared term reads"):
        uc.require_certified_term(held, (7.0, 0.0, 1.0), 5)


@pytest.mark.parametrize("tamper, clause", [
    ({"closure": 2.1e-05}, "closure"),          # the free route's leak, observed
    ({"eigvec": 1.0e-03}, "eigvec residual"),
    ({"level_tracked": None}, "not one complete level"),
])
def test_an_unclosed_window_an_unconverged_vector_or_a_lost_level_is_refused(
        held, carbon_terms, tamper, clause):
    sol = replace(held, certificate={**held.certificate, **tamper})
    with pytest.raises(ValueError, match=clause):
        uc.require_certified_term(sol, D_EVEN, 5)


def test_a_cycle_capped_run_is_refused(held, carbon_terms):
    with pytest.raises(ValueError, match="not converged"):
        uc.require_certified_term(replace(held, conv="1.2e-05/200*"), D_EVEN, 5)


def test_a_split_tracked_level_is_refused_before_the_dump(
        vv_substrate, window, read_on_carbon, tmp_path, monkeypatch):
    # the route's excited form PICTURES a split level and returns; the
    # read does not: the fresh solve of the converged window shows one
    # 1D root lifted off its level, the state is not certified, nothing
    # is dumped under its name
    real = routes._cold_enough

    def split(*args, **kwargs):
        states, meters = real(*args, **kwargs)
        lifted = copy.copy(states[0].mc)
        e = np.array(np.atleast_1d(np.asarray(states[0].mc.e_cas)))
        e[3] += 1e-5                         # the lowest 1D root: 0.01 mEh off
        lifted.e_cas = e
        return [State(lifted, st.root) for st in states], meters

    monkeypatch.setattr(routes, "_cold_enough", split)
    calls = []
    monkeypatch.setattr(uc, "dump", lambda *a: calls.append(a))
    with pytest.raises(ValueError, match="not one complete level"):
        uc.solve(vv_substrate, "1D@2p", True)
    assert calls == [] and not (tmp_path / "rungs").exists()


# -------------------------------------------------------- the archived store

def test_the_archived_records_are_refused_by_the_gate():
    # they predate it: no level verdict, no per-root readings; a frozen
    # level shows no component count
    r = next(x for x in ARCHIVE["records"] if x["state"] == "5Lo@6-13")
    assert any("not one complete level" in e for e in uc.refusals(r))
    assert any("no L^2 reading" in e for e in uc.refusals(r))
    f = next(x for x in ARCHIVE["records"] if x["state"] == "5Lo@6-13/7Mo")
    # a frozen level of the archived store shows neither a count nor a flag
    assert uc.refusals(f) == ["no certificates: the state did not pass the term gate"]


def test_the_archived_store_renders_with_every_number_kept_and_named():
    text, rows = uc.tables(ARCHIVE["meta"], ARCHIVE["records"],
                           ARCHIVE["comparisons"])
    assert "† the archived convention: root-0 E_CAS plus the term-mean E2" in text
    # the totals of one state under both conventions, the archived one marked
    assert ("-387.345 / -10.5402 | -387.334 / -10.5399 †" in text)
    # a frozen level against the parent: root 0 against root 0 (the
    # archived render mixed the parent's term-mean price in: +31.906)
    assert ("| `5Lo@6-13/7Mo` | -13.588 / -0.3698 | +45.505 / +1.2382 | "
            "+31.916 / +0.8685 |") in text
    # each comparison: its root-0 row beside the archived one, labelled
    assert ("| `7Mo@6-13` | `5Lo@6-13` | no (a term gap) | root0 | "
            "+17.211 / +0.4683 | -51.153 / -1.3919 | -33.942 / -0.9236 |") in text
    assert "| legacy † | +17.211 / +0.4683 | -51.141 / -1.3916 | -33.930 / -0.9233 |" in text
    assert "their records predate the term gate" in text
    assert len(rows) == 20 and rows[0][5] == "e_cas_root0_meh"


def test_readouts_keep_the_conventions_apart():
    by = {r["state"]: r for r in ARCHIVE["records"]}
    a, b = by["5Lo@4-12m"], by["5Lo@6-13"]
    ro = uc.readouts(b)
    assert ro["e_cas_root0_meh"] == b["e_cas_meh"]
    assert ro["e_cas_term_mean_meh"] is None and ro["total_term_mean_meh"] is None
    assert ro["total_legacy_meh"] == b["total_term_meh"]
    assert uc.readouts(by["5Lo@6-13/7Mo"])["total_legacy_meh"] is None
    d = uc.readout_deltas(a, b)                      # to minus from
    assert d["root0"]["total"] == pytest.approx(-2.698646, abs=1e-5)
    assert d["term_mean"]["e2"] == pytest.approx(+8.341657, abs=1e-5)
    assert d["term_mean"]["total"] is None and d["term_mean"]["e_cas"] is None
    assert uc.readout_deltas(b, a)["root0"]["total"] == pytest.approx(+2.698646, abs=1e-5)


# ------------------------------------------------------------------ provenance

def test_the_input_fingerprint_is_the_archived_run_hash_recipe():
    h = {rel: hashlib.sha256(rel.encode()).hexdigest() for rel in uc.HASHED}
    fed, dig = uc.fingerprints(h, True, list(uc.STATES), "code")
    recipe = hashlib.sha256("".join(h[k] for k in uc.HASHED).encode()
                            + f"|{version('pyscf')}|True".encode()).hexdigest()
    assert fed == recipe
    # a subset shares the inputs (the fingerprint) and nothing else
    fed2, dig2 = uc.fingerprints(h, True, ["5Lo@6-13"], "code")
    assert fed2 == fed and dig2 != dig
    assert uc.fingerprints(h, True, list(uc.STATES), "other code")[1] != dig
    assert uc.fingerprints(h, True, list(uc.STATES), "code") == (fed, dig)


def test_the_code_digest_follows_the_sources(tmp_path, monkeypatch):
    for rel, text in (("scripts/u14e/u14e_correlation.py", b"print(1)\n"),
                      ("scripts/u14e/vv/a.py", b"x = 1\n"),
                      ("src/atomterm/b.py", b"y = 2\n")):
        p = tmp_path / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(text)
    monkeypatch.setattr(uc, "HOME", tmp_path)
    first = uc.code_digest()
    assert len(first) == 64
    (tmp_path / "src/atomterm/b.py").write_bytes(b"y = 3\n")
    assert uc.code_digest() != first


# -------------------------------------------------------------------- the store

def test_the_canonical_files_are_the_full_campaign_s(tmp_path):
    store, table, csvt = uc.output_paths(list(uc.STATES), None)
    assert (store, table, csvt) == (
        uc.OUT / "term_correlation.json", uc.OUT / "TERM_CORRELATION.md",
        uc.OUT / "TERM_CORRELATION.csv")
    assert uc.output_paths(["5Lo@6-13"], tmp_path / "probe.v2") == tuple(
        tmp_path / f"probe.v2.{e}" for e in ("json", "md", "csv"))


def test_a_subset_without_a_prefix_is_refused_before_any_calculation(
        tmp_path, monkeypatch):
    out = tmp_path / "scripts" / "u14e"
    out.mkdir(parents=True)
    keep = {}
    for name in ("term_correlation.json", "TERM_CORRELATION.md",
                 "TERM_CORRELATION.csv"):
        dst = out / name                   # the canonical files, read-only
        dst.write_bytes((ROOT / "scripts/u14e" / name).read_bytes())
        dst.chmod(0o444)
        keep[name] = dst.read_bytes()
    monkeypatch.setattr(uc, "OUT", out)

    def no_calculation(*args, **kwargs):
        raise AssertionError("a calculation started")

    monkeypatch.setattr(uc.Substrate, "load", no_calculation)
    with pytest.raises(ValueError, match="--output-prefix"):
        uc.main(["--states", "5Lo@6-13"])
    with pytest.raises(ValueError, match="does not write the canonical store"):
        uc.main(["--states", "5Lo@6-13", "--output-prefix",
                 str(out / "term_correlation")])
    assert {p.name: p.read_bytes() for p in out.iterdir()} == keep
    # under its own prefix the subset is a probe: it reaches the
    # calculation and touches nothing canonical
    with pytest.raises(AssertionError, match="a calculation started"):
        uc.main(["--states", "5Lo@6-13", "--output-prefix", str(tmp_path / "p")])
    assert not (tmp_path / "p.json").exists()


def _schema2():
    """The archived store as a VALID schema-2 one: its energies named by
    convention, its optimized states given in-band readings (the
    verdict and the per-root ranges are synthetic; the archived meters
    stay), its frozen levels their counts."""
    out = copy.deepcopy(ARCHIVE)
    for r in out["records"]:
        key, n = uc.TERMS[r["term"]][1], uc.TERMS[r["term"]][2]
        own = r["e2_term_mean_meh"] is not None
        r["e_cas_root0_meh"] = r.pop("e_cas_meh")
        r.pop("total_term_meh")
        r.pop("run_hash")
        r.update(e_cas_term_mean_meh=r["e_cas_root0_meh"] if own else None,
                 e_cas_term_spread_meh=3e-6 if own else None,
                 total_term_mean_meh=(r["e_cas_root0_meh"] + r["e2_term_mean_meh"]
                                      if own else None),
                 frozen=not own, components=n, code_digest="c",
                 input_fingerprint="f", run_digest="d")
        if own:
            r["certificates"].update(
                level_tracked=0, components=n, spread_meh=3e-6,
                l2=(key[0] - 1e-7, key[0] + 2e-7),
                s2=(key[1] - 1e-7, key[1] + 2e-7),
                purity=r["certificates"]["purity"] or (1.5e-06, 6.4e-11))
    out["meta"].update(schema=uc.SCHEMA, settings={"policy": uc.POLICY},
                       input_fingerprint="f", run_digest="d", code_digest="c")
    out["comparisons"] = [uc.deltas(out["records"], x, y, same)
                          for x, y, same in uc.COMPARISONS]
    return out


def test_a_certified_store_publishes_and_validates(tmp_path):
    s = _schema2()
    uc.validate_store(s["meta"], s["records"], s["comparisons"])
    paths = uc.output_paths(list(uc.STATES), tmp_path / "run")
    uc.publish(paths, s["meta"], s["records"], s["comparisons"])
    back = json.loads(paths[0].read_text())
    assert back["records"] == json.loads(json.dumps(s["records"]))
    uc.validate_store(back["meta"], back["records"], back["comparisons"])
    assert paths[1].exists() and paths[2].exists()
    assert "| root0 |" in paths[1].read_text()


@pytest.mark.parametrize("breakit, clause", [
    (lambda s: s["records"][1]["certificates"].pop("level_tracked"),
     "5Lo@6-13: the tracked roots are not one complete level"),
    (lambda s: s["records"][1].update(conv="9.9e-01/200*"),
     "5Lo@6-13: not converged"),
    (lambda s: s["records"][5].update(components=16),
     "a frozen level of 16 components; the term has 17"),
    (lambda s: s["records"][2].update(partition_policy="default"),
     "7Mo@6-13: partition policy 'default'"),
    (lambda s: s["records"][2]["certificates"].update(closure=1e-3),
     "7Mo@6-13: closure 1.00e-03, above 1e-10"),
    (lambda s: s["records"][2]["certificates"].update(parity=(-1.0, 0.5)),
     "7Mo@6-13: parity reads"),
    (lambda s: s["records"][0].update(code_digest="another"),
     "5Lo@4-12m: code_digest is not the run's"),
    (lambda s: s["records"][5].update(solved_in="nowhere"),
     "frozen in 'nowhere'"),
    (lambda s: s["records"][2].update(class_sum_dev_meh=1.0),
     "class sum misses the kernel"),
    (lambda s: s["meta"].update(settings={"policy": "default"}),
     "the declared policy 'default' is not 'as_solved'"),
    (lambda s: s["records"].append(copy.deepcopy(s["records"][0])),
     "duplicate state key"),
])
def test_an_uncertified_or_mixed_store_is_refused_before_it_is_written(
        tmp_path, breakit, clause):
    s = _schema2()
    breakit(s)
    paths = uc.output_paths(list(uc.STATES), tmp_path / "run")
    with pytest.raises(ValueError, match="refused before publication") as err:
        uc.publish(paths, s["meta"], s["records"], s["comparisons"])
    assert clause in str(err.value)
    assert not any(p.exists() for p in paths)


# -------------------------------------------------------------- the comparisons

def _pair():
    s = _schema2()
    return s["records"]


def test_no_delta_joins_records_of_different_provenance():
    recs = _pair()
    a = next(r for r in recs if r["state"] == "5Lo@6-13")
    for key in uc.PROVENANCE:
        b = copy.deepcopy(next(r for r in recs if r["state"] == "7Mo@6-13"))
        b[key] = "changed"
        with pytest.raises(ValueError, match=f"differ in {key}"):
            uc.comparison_compatible(a, b)
    b = next(r for r in recs if r["state"] == "7Mo@6-13")
    uc.comparison_compatible(a, b)                     # one provenance: allowed
    # not certified: refused whatever the provenance
    lost = copy.deepcopy(b)
    lost["certificates"]["level_tracked"] = None
    with pytest.raises(ValueError, match="not certified"):
        uc.comparison_compatible(a, lost)
    # the archived records: no code digest on either side is one answer
    arch = {r["state"]: r for r in ARCHIVE["records"]}
    with pytest.raises(ValueError, match="not certified"):
        uc.comparison_compatible(arch["5Lo@6-13"], arch["7Mo@6-13"])


def test_deltas_name_the_terms_the_orbitals_and_each_convention():
    recs = _pair()
    d = uc.deltas(recs, "7Mo@6-13", "5Lo@6-13", False)     # to minus from
    assert d["term_keys"] == [[90.0, 12.0, -1.0], [72.0, 6.0, -1.0]]
    assert d["orbitals"] == "own optima" and d["same_term"] is False
    assert d["root0"]["e2"] == pytest.approx(-51.153155, abs=1e-5)
    assert d["term_mean"]["e2"] == pytest.approx(-51.141040, abs=1e-5)
    assert d["root0"]["total"] == pytest.approx(-33.942346, abs=1e-5)
    # the synthetic term-mean total of an exactly degenerate CAS term
    assert d["term_mean"]["total"] == pytest.approx(-33.930230, abs=1e-5)
    same = uc.deltas(recs, "5Lo@4-12m", "5Lo@6-13", True)
    assert same["term_keys"][0] == same["term_keys"][1]
    with pytest.raises(ValueError, match="not the same term"):
        uc.deltas(recs, "7Mo@6-13", "5Lo@6-13", True)
    with pytest.raises(ValueError, match="is a frozen level"):
        uc.deltas(recs, "5Lo@6-13/7Mo", "5Lo@6-13", False)


# ------------------------------------------------ a certified run, end to end

def test_a_certified_run_publishes_and_renders_the_same_from_memory_and_file(
        vv_substrate, read_on_carbon, tmp_path, monkeypatch):
    monkeypatch.setattr(uc, "CODE", "c")
    monkeypatch.setattr(uc, "FINGERPRINT", "f")
    monkeypatch.setattr(uc, "DIGEST", "d")
    run = uc.solve(vv_substrate, "1D@2p", True)
    assert (tmp_path / "rungs" / "review_1D_2p.chk").exists()
    levels = uc.frozen_levels(vv_substrate, run)
    assert sorted(lev["term"] for lev in levels) == ["1D", "1S", "3P"]
    assert all(lev["components"] == CARBON_TERMS[lev["term"]][2] for lev in levels)
    records = [uc.record(vv_substrate, r) for r in [run] + levels]
    meta = {"schema": uc.SCHEMA, "when": "t", "pyscf": version("pyscf"),
            "tie": True, "settings": uc.run_settings(["1D@2p"], True),
            "hashes": uc.HASHES, "input_fingerprint": "f", "run_digest": "d",
            "code_digest": "c"}
    paths = uc.output_paths(["1D@2p"], tmp_path / "carbon")
    uc.publish(paths, meta, records, [])
    back = json.loads(paths[0].read_text())
    uc.validate_store(back["meta"], back["records"], [])
    # the electrons-per-l keys are ints in memory and strings in the
    # file: one render for both (the fresh run's own render once
    # crashed here, after the store was written)
    assert uc.tables(meta, records, []) == uc.tables(back["meta"], back["records"], [])
    own = back["records"][0]
    assert own["components"] == 5 and own["e_cas_term_mean_meh"] is not None
    assert own["total_term_mean_meh"] == pytest.approx(
        own["e_cas_term_mean_meh"] + own["e2_term_mean_meh"])
    assert back["records"][1]["e2_term_mean_meh"] is None
    # what was dumped is what was certified: the loader returns each
    # root's own vector, energy and partition, and re-meters the term
    loaded = uc.load_review("1D@2p", vv_substrate)
    assert [st.e_cas for st in loaded] == [st.e_cas for st in run["states"]]
    assert all(np.array_equal(x.ci, y.ci) for x, y in zip(loaded, run["states"]))
    again = uc.term_readings(loaded, run["certificates"], True)
    for k in ("l2", "s2", "parity", "purity", "spread_meh", "components"):
        assert again[k] == run["certificates"][k]
    monkeypatch.setattr(uc.Substrate, "load", lambda: vv_substrate)
    monkeypatch.setattr(uc, "OUT", tmp_path / "nowhere")      # no store to read
    assert uc.certify(["1D@2p"]) == 0
