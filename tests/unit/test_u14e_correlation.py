"""The term-resolved correlation read's instrument
(`scripts/u14e/u14e_correlation.py`), pinned on the frozen carbon
reference (``tests/carbon_reference.py``; no SCF) and on the committed
archived store.

THE TERM GATE certifies a held term, a two-key term, and refuses a
switched root, a root of the right (L^2, S^2) but the wrong parity, an
incomplete or a split level, an unclosed window, an unconverged
readout, a lost level and a cycle-capped run; a refusal carries its
readings, is recorded beside the run, and stops the campaign before
anything is dumped.  THE TARGETS: the canonical files are the full
campaign's; a probe writes only files that are new or untracked, and
dumps beside its prefix.  ONE CARBON RUN, published end to end under a
prefix (solve -> gate -> dump -> levels -> records -> validation ->
tables), pins the record's readouts, the frozen levels' readings, the
validator's every refusal, the page and the CSV from memory and from
the file, ``--render``, ``--certify`` and the loader.  THE CERTIFIED
RERUN'S QUESTION: the archived (schema-1) store is read, every banded
quantity judged, the classes reported.  THE PROVENANCE: the input
fingerprint is the archived run hash's recipe; the run digest separates
code and settings."""

import copy
import csv
import hashlib
import json
from dataclasses import replace
from importlib.metadata import version
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

import u14e_correlation as uc
import vv.routes as routes
from vv.channels import Channel, channel_block, virtual_spectrum
from vv.routes import State, radial_sa
from vv.windows import window_with_channels

pytestmark = pytest.mark.fast

ROOT = Path(__file__).resolve().parents[2]
ARCHIVED = json.loads((ROOT / "scripts/u14e/term_correlation.json").read_text())

# the frozen carbon reference's 2p^2 window: (<L^2>, <S^2>, parity), components
D_EVEN = (6.0, 0.0, 1.0)     # 1D, held over the 3P ground by its spin
P_EVEN = (2.0, 2.0, 1.0)     # 3P, the window's ground
CARBON_TERMS = {
    "1D": ("1D of 2p^2 (even)", D_EVEN, 5),
    "3P": ("3P of 2p^2 (even)", P_EVEN, 3),
    "1S": ("1S of 2p^2 (even)", (0.0, 0.0, 1.0), 1),
}
CARBON_STATES = {"1D@2p": ("1D", 0), "3P@2p": ("3P", None)}


def _on_carbon(m, window):
    """Declare the read's terms and states on the carbon window."""
    m.setattr(uc, "TERMS", CARBON_TERMS)
    m.setattr(uc, "STATES", {tag: (lambda sub: window, term, spin)
                             for tag, (term, spin) in CARBON_STATES.items()})
    m.setattr(uc, "COMPARISONS", (("3P@2p", "1D@2p", False),))
    m.setattr(uc, "SHOWN_WINDOW", "1D@2p")


def _identity(e_rohf):
    """A run identity on the carbon reference (declared digests)."""
    return uc.Identity(float(e_rohf), {rel: "h" for rel in uc.HASHED},
                       "f", "d", "c")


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
def on_carbon(monkeypatch, window):
    """The read declared on the carbon window."""
    _on_carbon(monkeypatch, window)


@pytest.fixture(scope="module")
def published(vv_substrate, window, tmp_path_factory):
    """One carbon run, published end to end under a prefix of a
    temporary directory -- what the certified rerun does on uranium:
    both declared states solved and gated, their windows' levels
    frozen, the records made, the store validated and written."""
    prefix = tmp_path_factory.mktemp("run") / "carbon"
    identity = _identity(vv_substrate.mf.e_tot)
    with pytest.MonkeyPatch.context() as m:
        _on_carbon(m, window)
        runs = [uc.solve(vv_substrate, tag, identity, prefix)
                for tag in CARBON_STATES]
        levels = [lev for run in runs for lev in
                  uc.frozen_levels(vv_substrate, run, identity)]
        records = [uc.record(identity, run) for run in runs + levels]
        meta = {"schema": uc.SCHEMA, "when": "t", "pyscf": version("pyscf"),
                "hashes": identity.hashes, "input_fingerprint": "f",
                "run_digest": "d", "code_digest": "c"}
        paths = uc.output_paths(list(CARBON_STATES), prefix)
        uc.write_store(paths, meta, records)
    yield SimpleNamespace(prefix=prefix, identity=identity, runs=runs,
                          levels=levels, records=records, meta=meta,
                          paths=paths, paths_of=uc.output_paths, sub=vv_substrate,
                          window=window)


def _own(published, tag):
    """An optimized state's record of the published run (a copy)."""
    return copy.deepcopy(next(r for r in published.records
                               if r["state"] == tag))


# ------------------------------------------------------------------- the gate

def test_the_held_term_is_certified_with_its_readings(held, carbon_terms):
    # the route's excited form refused nothing (the triplet below is
    # disclosed, not refused); the gate meters the tracked roots itself
    assert held.certificate["foreign_below"][0] == 3
    c = uc.require_certified_term(held, D_EVEN, 5)
    assert c["components"] == 5 and c["level"] == 0
    assert max(abs(6.0 - x) for x in c["l2"]) < 1e-9            # observed 1.5e-14
    assert max(abs(x) for x in c["s2"]) < 1e-9                  # observed 2.4e-29
    assert min(c["parity"]) > 1.0 - 1e-9                        # observed 1 - 1.1e-16
    assert c["purity"][0] < 1e-10 and c["purity"][1] < 1e-10    # observed (0.0, 4.9e-29)
    assert c["closure"] < 1e-12                                 # observed 7.5e-16
    assert c["eigvec"] < 1e-7                                   # observed 7.7e-16
    assert c["spread_meh"] < 1e-9                               # observed 0.0
    assert "parity" in c and "level_tracked" not in c


def test_a_two_key_term_is_certified_without_a_parity(held, monkeypatch):
    monkeypatch.setattr(uc, "TERMS", {"1D": ("1D of 2p^2", (6.0, 0.0), 5)})
    c = uc.require_certified_term(held, (6.0, 0.0), 5)
    assert "parity" not in c
    assert uc.identity_refusals((6.0, 0.0), 5, c) == []


def test_a_switched_root_is_refused(held, carbon_terms, vv_substrate, window):
    # a 3P root where the term's fifth component should be: the gate
    # meters the roots it is given, whatever the route reported
    states, _meters = routes._cold(vv_substrate, window, window.mo, 9)
    switched = replace(held, states=held.states[:4] + (states[0],))
    with pytest.raises(uc.TermRefused, match=r"S\^2 reads") as err:
        uc.require_certified_term(switched, D_EVEN, 5)
    assert err.value.refusals and err.value.certificates["components"] == 5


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
    with pytest.raises(uc.TermRefused, match=r"parity reads.*the term's key 1") as err:
        uc.require_certified_term(switched, P_EVEN, 3)
    # the (L^2, S^2) clauses alone let this root through
    assert "L^2 reads" not in str(err.value) and "S^2 reads" not in str(err.value)


def test_an_incomplete_term_is_refused(held, carbon_terms):
    with pytest.raises(uc.TermRefused, match="4 components; the term has 5"):
        uc.require_certified_term(replace(held, states=held.states[:4]), D_EVEN, 5)


def test_an_undeclared_term_is_refused(held, carbon_terms):
    with pytest.raises(ValueError, match="no declared term reads"):
        uc.require_certified_term(held, (7.0, 0.0, 1.0), 5)


@pytest.mark.parametrize("tamper, clause", [
    ({"closure": 2.1e-05}, "closure"),          # the free route's leak, observed
    ({"eigvec": 1.0e-03}, "eigvec residual"),
    ({"level_tracked": None}, "not one complete level"),
])
def test_a_tampered_route_reading_is_refused(held, carbon_terms, tamper, clause):
    sol = replace(held, certificate={**held.certificate, **tamper})
    with pytest.raises(uc.TermRefused, match=clause):
        uc.require_certified_term(sol, D_EVEN, 5)


def test_a_cycle_capped_run_is_refused_by_the_gate(held, carbon_terms):
    with pytest.raises(uc.TermRefused, match="not converged"):
        uc.require_certified_term(replace(held, conv="1.2e-05/200*"), D_EVEN, 5)


def test_a_split_tracked_level_is_recorded_and_stops_the_run_before_any_dump(
        vv_substrate, window, on_carbon, tmp_path, monkeypatch):
    # the route's excited form PICTURES a split level and returns; the
    # read does not: one 1D root of the fresh solve is lifted off its
    # level, the refusal is recorded beside the run, nothing is dumped
    # or published
    real = routes._cold_enough

    def split(*args, **kwargs):
        states, meters = real(*args, **kwargs)
        lifted = copy.copy(states[0].mc)
        e = np.array(np.atleast_1d(np.asarray(states[0].mc.e_cas)))
        e[3] += 1e-5                         # the lowest 1D root: 0.01 mEh off
        lifted.e_cas = e
        return [State(lifted, st.root) for st in states], meters

    monkeypatch.setattr(routes, "_cold_enough", split)
    monkeypatch.setattr(uc, "_sha", lambda rel: "h")
    monkeypatch.setattr(uc, "rohf_energy", lambda: float(vv_substrate.mf.e_tot))
    monkeypatch.setattr(uc.Substrate, "load", lambda: vv_substrate)
    dumped = []
    monkeypatch.setattr(uc, "dump", lambda *a, **k: dumped.append(a))
    prefix = tmp_path / "probe"
    assert uc.main(["--states", "1D@2p", "--output-prefix", str(prefix)]) == 1
    refused = json.loads(Path(f"{prefix}.refused.json").read_text())
    assert refused["state"] == "1D@2p"
    assert any("not one complete level" in line for line in refused["refusals"])
    assert refused["run_digest"] and dumped == []
    assert [p.name for p in tmp_path.iterdir()] == ["probe.refused.json"]


# ----------------------------------------------------------------- the targets

def test_the_canonical_files_are_the_full_campaign_s(tmp_path, monkeypatch,
                                                     on_carbon):
    out = tmp_path / "scripts" / "u14e"
    monkeypatch.setattr(uc, "OUT", out)
    assert uc.output_paths(list(CARBON_STATES), None) == (
        out / "term_correlation.json", out / "TERM_CORRELATION.md",
        out / "TERM_CORRELATION.csv")


def test_a_subset_needs_a_prefix(on_carbon):
    with pytest.raises(ValueError, match="--output-prefix"):
        uc.output_paths(["1D@2p"], None)


def test_a_prefixed_run_writes_only_files_that_are_new_or_untracked(
        tmp_path, on_carbon):
    # vv.json, the canonical store and the canonical tables are
    # committed: no prefix reaches them
    for stem in ("vv", "term_correlation", "TERM_CORRELATION"):
        with pytest.raises(ValueError, match="new or untracked"):
            uc.output_paths(["1D@2p"], uc.OUT / stem)
    assert uc.output_paths(["1D@2p"], tmp_path / "probe.v2") == tuple(
        tmp_path / f"probe.v2.{e}" for e in ("json", "md", "csv"))


def test_a_probe_dumps_beside_its_prefix_and_the_canonical_run_under_the_rungs(
        tmp_path, monkeypatch):
    rungs = tmp_path / "rungs"
    monkeypatch.setattr(uc, "RUNGS", rungs)
    assert uc.review_path("5Lo@6-13") == rungs / "review_5Lo_6-13.chk"
    assert uc.review_path("5Lo@6-13", tmp_path / "p") == tmp_path / "p_5Lo_6-13.chk"


def test_a_subset_is_refused_before_any_calculation(tmp_path, monkeypatch,
                                                    on_carbon):
    # the read-only fixture: the canonical files cannot be written, and
    # the refusal comes before any calculation starts
    out = tmp_path / "scripts" / "u14e"
    out.mkdir(parents=True)
    keep = {}
    for name in ("term_correlation.json", "TERM_CORRELATION.md",
                 "TERM_CORRELATION.csv"):
        dst = out / name                   # the canonical files, read-only
        dst.write_bytes(b"canonical\n")
        dst.chmod(0o444)
        keep[name] = dst.read_bytes()
    monkeypatch.setattr(uc, "OUT", out)

    def no_calculation(*args, **kwargs):
        raise AssertionError("a calculation started")

    monkeypatch.setattr(uc.Substrate, "load", no_calculation)
    with pytest.raises(ValueError, match="--output-prefix"):
        uc.main(["--states", "1D@2p"])
    assert {p.name: p.read_bytes() for p in out.iterdir()} == keep
    # under its own prefix the subset is a probe: it reaches the
    # calculation and touches nothing canonical
    with pytest.raises(AssertionError, match="a calculation started"):
        uc.main(["--states", "1D@2p", "--output-prefix", str(tmp_path / "p")])
    assert not (tmp_path / "p.json").exists()


# ----------------------------------------------------- a run, end to end (carbon)

def test_a_probe_dumps_its_states_beside_its_prefix(published):
    for run in published.runs:
        assert uc.review_path(run.tag, published.prefix).exists()
    assert not (uc.RUNGS / "review_1D_2p.chk").exists()


def test_what_was_dumped_is_what_was_certified(published):
    for run in published.runs:
        loaded, conv = uc.load_review(run.tag, published.sub, published.prefix)
        assert [st.e_cas for st in loaded] == [st.e_cas for st in run.states]
        assert all(np.array_equal(x.ci, y.ci) for x, y in zip(loaded, run.states))
        assert conv == run.conv


def test_a_frozen_level_carries_its_level_identity_readings(published):
    assert {(lev.term, lev.level) for lev in published.levels} == {
        (term, 0) for term in CARBON_TERMS}
    for lev in published.levels:
        c, key = lev.certificates, CARBON_TERMS[lev.term][1]
        assert c["components"] == CARBON_TERMS[lev.term][2]
        assert lev.frozen and lev.conv is None
        assert max(abs(key[0] - x) for x in c["l2"]) < 1e-9
        assert max(abs(key[2] - x) for x in c["parity"]) < 1e-9
        assert c["spread_meh"] < 1e-9                 # observed 0.0


def test_an_optimized_record_names_every_energy_by_its_readout(published):
    r = _own(published, "1D@2p")
    assert r["e_cas_root0_meh"] == r["e_cas_roots_meh"][0]
    assert len(r["e_cas_roots_meh"]) == len(r["e2_roots_meh"]) == 5
    assert r["e2_term_mean_meh"] == pytest.approx(sum(r["e2_roots_meh"]) / 5)
    assert r["total_term_mean_meh"] == pytest.approx(
        np.mean(np.array(r["e_cas_roots_meh"]) + r["e2_roots_meh"]))
    assert r["total_root0_meh"] == pytest.approx(
        r["e_cas_root0_meh"] + r["e2_root0_meh"])


def test_a_frozen_record_has_no_term_mean(published):
    f = copy.deepcopy(next(x for x in published.records if x["frozen"]))
    assert f["e2_root0_meh"] is not None and f["total_root0_meh"] is not None
    assert f["e2_term_mean_meh"] is None and f["total_term_mean_meh"] is None


def test_a_record_carries_the_run_identity_and_the_provenance(published):
    r = _own(published, "1D@2p")
    assert (r["input_fingerprint"], r["run_digest"], r["code_digest"]) == ("f", "d", "c")
    assert r["pyscf"] == version("pyscf")
    assert set(uc.PROVENANCE) <= set(r)
    assert [r[k] for k in ("reference_hash", "basis_hash", "ecp_hash")] == ["h"] * 3


def test_the_archived_records_are_refused_as_not_schema_two():
    # they predate the gate: no level verdict, no per-root readings, no
    # frozen flag -- the clauses cannot even be read
    own = next(x for x in ARCHIVED["records"] if x["state"] == "5Lo@6-13")
    with pytest.raises(KeyError):
        uc.refusals(own)
    with pytest.raises(ValueError, match="not a schema-2 record") as err:
        uc.validate_store(ARCHIVED["meta"], ARCHIVED["records"])
    assert "schema None, not 2" in str(err.value)


def _store(published):
    """A mutable copy of the published run's store."""
    return copy.deepcopy(published.meta), copy.deepcopy(published.records)


REFUSES = [
    (lambda m, r: m.update(schema=1), "schema 1, not 2"),
    (lambda m, r: r.append(copy.deepcopy(r[0])), "duplicate state key"),
    (lambda m, r: next(x for x in r if x["frozen"]).update(solved_in="nowhere"),
     "frozen in 'nowhere'"),
    (lambda m, r: r[1].update(pyscf="0.0"), "the records differ in pyscf"),
    (lambda m, r: [x.update(run_digest="zzz") for x in r],
     "the records' run_digest is not the run's"),
    (lambda m, r: m["hashes"].update({uc.HASHED[0]: "other"}),
     "the records' reference_hash is not the run's"),
    (lambda m, r: [x.update(partition_policy="default") for x in r],
     "the records' partition policy 'default' is not 'as_solved'"),
    (lambda m, r: r[0].update(class_sum_dev_meh=1.0),
     "the class sum misses the kernel"),
    (lambda m, r: r[0]["certificates"].update(level=None),
     "1D@2p: the tracked roots are not one complete level"),
    (lambda m, r: r[0].pop("frozen"), "not a schema-2 record"),
]


def test_the_published_store_validates(on_carbon, published):
    uc.validate_store(published.meta, published.records)


@pytest.mark.parametrize("breakit, clause", REFUSES)
def test_the_validator_refuses_what_is_not_one_certified_provenance(
        on_carbon, published, breakit, clause):
    meta, records = _store(published)
    breakit(meta, records)
    with pytest.raises(ValueError) as err:
        uc.validate_store(meta, records)
    assert clause in str(err.value)


def test_nothing_is_written_when_the_store_is_refused(on_carbon, published,
                                                      tmp_path):
    meta, records = _store(published)
    records[0]["certificates"]["level"] = None
    paths = uc.output_paths(list(CARBON_STATES), tmp_path / "x")
    with pytest.raises(ValueError, match="refused"):
        uc.write_store(paths, meta, records)
    assert not any(p.exists() for p in paths)


# ------------------------------------------------------------------ renders

def test_the_page_and_the_csv_render_the_same_from_memory_and_from_the_store(
        on_carbon, published):
    store = json.loads(published.paths[0].read_text())
    assert uc.page(published.meta, published.records) == uc.page(
        store["meta"], store["records"])
    rows = uc.csv_rows(published.records)
    assert uc.csv_rows(store["records"]) == rows
    assert list(csv.reader(published.paths[2].open(newline=""))) == [
        ["" if v is None else str(v) for v in row] for row in rows]
    assert published.paths[1].read_text() == uc.page(published.meta, published.records)


def test_the_page_shows_each_comparison_under_each_readout(on_carbon, published):
    text = uc.page(published.meta, published.records)
    for conv in ("root0", "term_mean"):
        assert f"| `3P@2p` | `1D@2p` | no (a term gap) | {conv} |" in text


def test_the_frozen_levels_are_shown_against_the_parent_root_0(on_carbon,
                                                               published):
    parent = next(r for r in published.records if r["state"] == "1D@2p")
    lev = next(r for r in published.records if r["state"] == "1D@2p/3P")
    row = (f"| `1D@2p/3P` | {uc._both(lev['e_cas_root0_meh'] - parent['e_cas_root0_meh'])} "
           f"| {uc._both(lev['e2_root0_meh'] - parent['e2_root0_meh'])} | "
           f"{uc._both(lev['total_root0_meh'] - parent['total_root0_meh'])} |")
    assert row in uc.page(published.meta, published.records)


def test_the_csv_names_every_readout(on_carbon, published):
    header = uc.csv_rows(published.records)[0]
    assert all(f"{q}_{c}_meh" in header for q, c in uc.READOUTS)


# -------------------------------------------------------------- the comparisons

def test_the_comparisons_are_a_view_of_the_records(on_carbon, published):
    (d,) = uc.comparisons(published.records)
    assert (d["from"], d["to"], d["orbitals"]) == ("3P@2p", "1D@2p", "own optima")
    assert uc.comparisons([r for r in published.records
                           if r["state"] != "3P@2p"]) == []
    assert "comparisons" not in json.loads(published.paths[0].read_text())


def test_deltas_are_to_minus_from_under_each_readout(on_carbon, published):
    (d,) = uc.comparisons(published.records)
    three, one = (next(r for r in published.records if r["state"] == t)
                  for t in ("3P@2p", "1D@2p"))
    assert d["root0"]["e_cas"] == pytest.approx(
        one["e_cas_root0_meh"] - three["e_cas_root0_meh"])
    assert d["term_mean"]["total"] == pytest.approx(
        one["total_term_mean_meh"] - three["total_term_mean_meh"])
    assert d["term_keys"] == [list(P_EVEN), list(D_EVEN)]


@pytest.mark.parametrize("key", uc.PROVENANCE)
def test_no_delta_joins_records_of_different_provenance(on_carbon, published,
                                                        key):
    records = copy.deepcopy(published.records)
    b = next(r for r in records if r["state"] == "1D@2p")
    b[key] = "changed"
    with pytest.raises(ValueError, match=f"differ in {key}"):
        uc.comparison_compatible(next(r for r in records if r["state"] == "3P@2p"), b)


def test_an_uncertified_record_is_never_compared(on_carbon, published):
    records = copy.deepcopy(published.records)
    next(r for r in records if r["state"] == "1D@2p")["certificates"]["level"] = None
    with pytest.raises(ValueError, match="not certified"):
        uc.comparisons(records)


def test_a_frozen_level_is_compared_where_it_lies(on_carbon, published):
    with pytest.raises(ValueError, match="is a frozen level"):
        uc.deltas(published.records, "1D@2p/3P", "1D@2p", False)


def test_a_claimed_same_term_of_two_terms_is_refused(on_carbon, published):
    with pytest.raises(ValueError, match="not the same term"):
        uc.deltas(published.records, "3P@2p", "1D@2p", True)


# ------------------------------------------------------------ render, certify

def test_render_redraws_a_validated_store_byte_for_byte(on_carbon, published):
    before = [p.read_bytes() for p in published.paths[1:]]
    assert uc.main(["--render", "--output-prefix", str(published.prefix)]) == 0
    assert [p.read_bytes() for p in published.paths[1:]] == before


def test_render_refuses_the_archived_store(on_carbon, tmp_path):
    stem = tmp_path / "archived"
    Path(f"{stem}.json").write_text(json.dumps(ARCHIVED))
    with pytest.raises(SystemExit, match="archived schema-1 store"):
        uc.main(["--render", "--output-prefix", str(stem)])
    assert not Path(f"{stem}.md").exists()


def test_render_refuses_a_tampered_store(on_carbon, published, tmp_path):
    stem = tmp_path / "tampered"
    store = json.loads(published.paths[0].read_text())
    store["records"][0]["certificates"]["level"] = None
    Path(f"{stem}.json").write_text(json.dumps(store))
    with pytest.raises(ValueError, match="not one complete level"):
        uc.main(["--render", "--output-prefix", str(stem)])
    assert not Path(f"{stem}.md").exists()


def test_certify_re_meters_the_dumped_wavefunctions_clean(on_carbon, published,
                                                          monkeypatch, capsys):
    monkeypatch.setattr(uc.Substrate, "load", lambda: published.sub)
    tags = [run.tag for run in published.runs]
    assert uc.certify(tags, published.prefix) == 0
    out = capsys.readouterr().out
    assert "2 of 2 states clean" in out
    assert "level 0 (as stored)" in out and "as stored: parity " in out


def test_certify_names_a_dump_that_no_longer_passes(on_carbon, held, vv_substrate,
                                                    window, tmp_path, monkeypatch,
                                                    capsys):
    states, _meters = routes._cold(vv_substrate, window, window.mo, 9)
    switched = replace(held, states=held.states[:4] + (states[0],))
    uc.dump("1D@2p", switched, tmp_path / "probe")
    monkeypatch.setattr(uc.Substrate, "load", lambda: vv_substrate)
    assert uc.certify(["1D@2p"], tmp_path / "probe") == 1
    assert "NOT CERTIFIED" in capsys.readouterr().out


def test_a_missing_dump_is_named(on_carbon, vv_substrate, tmp_path):
    with pytest.raises(FileNotFoundError, match="_1D_2p.chk"):
        uc.load_review("1D@2p", vv_substrate, tmp_path / "nowhere")


# ----------------------------------------------- the certified rerun's question

def _archived_view(records):
    """A schema-1 view of records: the names the archived store used."""
    out = copy.deepcopy(records)
    for r in out:
        r["e_cas_meh"] = r.pop("e_cas_root0_meh")
        r["total_term_meh"] = r.pop("total_term_mean_meh")
    return {"meta": {"pyscf": "x", "run_hash": "archived"}, "records": out}


def _reproduce(records, archived):
    return uc.reproduction({"meta": {"run_digest": "d", "code_digest": "c",
                                     "pyscf": version("pyscf")}, "records": records},
                           archived)


def test_the_archived_store_is_read_and_a_faithful_rerun_reproduces_it(
        on_carbon, published):
    report, ok = _reproduce(published.records, _archived_view(published.records))
    assert ok and "**Reproduced**" in report and "OUTSIDE" not in report


def test_a_quantity_outside_its_band_fails_the_reproduction(on_carbon, published):
    new = copy.deepcopy(published.records)
    new[0]["e2_root0_meh"] += 0.2                    # the floor is 0.1 mEh
    report, ok = _reproduce(new, _archived_view(published.records))
    assert not ok and "NOT reproduced" in report and "OUTSIDE" in report


def test_the_e_cas_band_is_the_basin_s(on_carbon, published):
    new = copy.deepcopy(published.records)
    new[0]["e_cas_root0_meh"] += 5e-5                # 5e-08 Eh
    assert _reproduce(new, _archived_view(published.records))[1]
    new[0]["e_cas_root0_meh"] += 2e-4                # 2e-07 Eh
    assert not _reproduce(new, _archived_view(published.records))[1]


def test_the_classes_are_reported_not_banded(on_carbon, published):
    new = copy.deepcopy(published.records)
    new[0]["classes_meh"]["Sr"] -= 0.3              # moved between classes,
    new[0]["classes_meh"]["Si"] += 0.3              # the sum unchanged
    report, ok = _reproduce(new, _archived_view(published.records))
    assert ok
    assert f"| `1D@2p` | `Sr` | {new[0]['classes_meh']['Sr']:+.3f} |" in report


def test_the_committed_archived_store_is_read_under_its_own_names():
    # the schema-1 store against its own numbers under the schema-2
    # names: every banded quantity equal to the digit (4 own states x
    # [4 energies + 4 l populations], 15 frozen levels x [3 + 4])
    new = {"meta": {"run_digest": "n", "code_digest": "c", "pyscf": "2.13.1"},
           "records": [{**r, "e_cas_root0_meh": r["e_cas_meh"]}
                       for r in ARCHIVED["records"]]}
    report, ok = uc.reproduction(new, ARCHIVED)
    assert ok and "**Reproduced**: 137 of 137" in report


def test_compare_refuses_an_uncertified_store(on_carbon, published, tmp_path):
    stem = tmp_path / "bad"
    store = json.loads(published.paths[0].read_text())
    store["records"][0]["certificates"]["level"] = None
    Path(f"{stem}.json").write_text(json.dumps(store))
    with pytest.raises(ValueError, match="refused"):
        uc.compare(str(stem), str(published.paths[0]))
    assert not Path(f"{stem}.compare.md").exists()


def test_compare_writes_its_report_beside_the_run(on_carbon, published, capsys):
    assert uc.compare(str(published.prefix), str(published.paths[0])) == 0
    assert "Reproduced" in capsys.readouterr().out
    assert Path(f"{published.prefix}.compare.md").exists()


# ------------------------------------------------------------------ provenance

def _hashes():
    return {rel: hashlib.sha256(rel.encode()).hexdigest() for rel in uc.HASHED}


def test_the_input_fingerprint_is_the_archived_run_hash_recipe():
    h = _hashes()
    assert uc.fingerprints(h, list(uc.STATES), "code")[0] == hashlib.sha256(
        "".join(h[k] for k in uc.HASHED).encode()
        + f"|{version('pyscf')}|True".encode()).hexdigest()


def test_a_subset_shares_the_fingerprint_and_never_the_digest():
    h = _hashes()
    fed, dig = uc.fingerprints(h, list(uc.STATES), "code")
    assert uc.fingerprints(h, ["5Lo@6-13"], "code")[0] == fed
    assert uc.fingerprints(h, ["5Lo@6-13"], "code")[1] != dig
    assert uc.fingerprints(h, list(uc.STATES), "other code")[1] != dig
    assert uc.fingerprints(h, list(uc.STATES), "code") == (fed, dig)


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
