"""Dependency-free checks of the offline audit (scripts/u14e/
correlation_audit.py) on the committed store; run with
python -m unittest discover -s tests/offline."""

import copy
import importlib.util
import json
import re
import tempfile
import unittest
from pathlib import Path

try:
    import pytest
except ImportError:      # the offline tier also runs under plain unittest
    pytest = None
if pytest is not None:
    pytestmark = pytest.mark.fast

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "scripts/u14e/correlation_audit.py"
spec = importlib.util.spec_from_file_location("correlation_audit", SOURCE)
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)

GAP = 33.93023048824945          # 7M° − 5L° after E2, mEh (the archived store)


def _schema_two():
    """The archived store as a schema-2 one: every energy named by its
    readout convention (an exactly degenerate CAS term: mean = root 0)."""
    temp = copy.deepcopy(audit.load_checked()[0])
    for r in temp["records"]:
        r["e_cas_root0_meh"] = r.pop("e_cas_meh")
        r["total_term_mean_meh"] = r.pop("total_term_meh")
        r["e_cas_term_mean_meh"] = (None if r["e2_term_mean_meh"] is None
                                    else r["e_cas_root0_meh"])
        r["code_digest"] = "one-code"
    temp["meta"]["run_digest"] = temp["meta"].pop("run_hash")
    return temp


class HistoricalCorrelationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.store, cls.states, cls.hash = audit.load_checked()

    def _refused(self, store, pattern):
        """A tampered store, written to a temporary file, is refused with
        a message matching ``pattern``."""
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "store.json"
            path.write_text(json.dumps(store))
            with self.assertRaisesRegex(ValueError, pattern):
                audit.load_checked(path)

    def test_the_archived_store_is_what_it_claims(self):
        self.assertEqual(len(self.store["records"]), 19)
        self.assertEqual(self.store["meta"]["pyscf"], "2.13.1")
        self.assertEqual(len(self.hash), 64)

    def test_physical_7s_probability_bounds(self):
        lo, hi = audit.bounds_from_mean(self.states["5Lo@6-13"]["electrons_per_l"]["0"])
        self.assertAlmostEqual(lo, 0.8234659297415228, places=12)
        self.assertAlmostEqual(hi, 0.9117329648707614, places=12)
        with self.assertRaises(ValueError):
            audit.bounds_from_mean(2.1)

    def test_root0_class_difference_vs_term_average(self):
        a, b = self.states["5Lo@6-13"], self.states["7Mo@6-13"]
        rows = audit.class_deltas(a, b)
        self.assertEqual(len(rows), 8)
        self.assertAlmostEqual(sum(x["delta_e_meh"] for x in rows), -51.15315536939181, places=8)
        self.assertAlmostEqual(a["e2_term_mean_meh"] - b["e2_term_mean_meh"], -51.141039636210905, places=8)

    def test_the_class_split_sums_to_the_class_difference(self):
        rows = audit.class_deltas(self.states["5Lo@6-13"], self.states["7Mo@6-13"])
        for row in rows:
            self.assertAlmostEqual(row["norm_term_meh"] + row["ratio_term_meh"],
                                   row["delta_e_meh"], places=9)

    def test_the_store_gap_is_7M_minus_5L_and_positive_after_e2(self):
        a, b = self.states["5Lo@6-13"], self.states["7Mo@6-13"]
        self.assertAlmostEqual(b["total_term_meh"] - a["total_term_meh"], GAP, places=6)

    def test_the_report_names_the_archived_total_convention(self):
        report, _ = audit.render(self.store, self.states, self.hash)
        self.assertIn("⁷M° − ⁵L°, both CAS(6,13)", report)
        self.assertIn("Δtotal = root-0 E_CAS + term-mean E2 (the archived convention)", report)

    def test_the_classes_where_the_norm_term_dominates_are_named_from_the_data(self):
        report, _ = audit.render(self.store, self.states, self.hash)
        sentence = next(s for s in report.split(". ") if "The norm term supplies" in s)
        self.assertIn("`Sr`", sentence.split(";")[0])
        self.assertIn("`Sir`", sentence.split(";")[0])
        self.assertIn("`Srs`", sentence.split(";")[1])

    def test_rejects_bad_class_sum(self):
        temp = copy.deepcopy(self.store)
        temp["records"][0]["classes_meh"]["Sr"] += 1
        self._refused(temp, "class-sum mismatch")

    def test_rejects_mixed_policy(self):
        temp = copy.deepcopy(self.store)
        next(r for r in temp["records"] if r["state"] == "7Mo@6-13")["partition_policy"] = "default"
        self._refused(temp, "incompatible runs.*partition_policy")

    def test_rejects_a_foreign_code_in_the_comparison(self):
        temp = copy.deepcopy(self.store)
        next(r for r in temp["records"] if r["state"] == "7Mo@6-13")["code_digest"] = "abc"
        self._refused(temp, "incompatible runs.*code_digest")

    def test_rejects_a_foreign_pyscf_in_the_comparison(self):
        temp = copy.deepcopy(self.store)
        next(r for r in temp["records"] if r["state"] == "7Mo@6-13")["pyscf"] = "2.13.0"
        self._refused(temp, "incompatible runs.*pyscf")

    def test_a_schema_two_store_reads_with_its_archived_numbers(self):
        temp = _schema_two()
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "schema2.json"
            path.write_text(json.dumps(temp))
            store, states, _ = audit.load_checked(path)
        a, b = states["5Lo@6-13"], states["7Mo@6-13"]
        self.assertEqual(a["e_cas_meh"], self.states["5Lo@6-13"]["e_cas_meh"])
        self.assertAlmostEqual(sum(x["delta_e_meh"] for x in audit.class_deltas(a, b)),
                               -51.15315536939181, places=8)
        self.assertAlmostEqual(b["total_term_meh"] - a["total_term_meh"], GAP, places=6)

    def test_a_schema_two_report_names_the_term_mean_convention(self):
        temp = _schema_two()
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "schema2.json"
            path.write_text(json.dumps(temp))
            store, states, digest = audit.load_checked(path)
        report, _ = audit.render(store, states, digest)
        self.assertIn("Δtotal = the term mean of the per-root totals", report)
        self.assertNotIn("the archived convention", report)

    def test_a_schema_two_hybrid_total_is_refused(self):
        # the term-mean total must be the mean of the per-root totals;
        # root-0 E_CAS plus term-mean E2 is another sum
        temp = _schema_two()
        next(r for r in temp["records"] if r["state"] == "7Mo@6-13")["total_term_mean_meh"] += 1e-3
        self._refused(temp, "term total-energy mismatch")

    def test_the_readme_gap_sentence_agrees_with_the_store(self):
        # a gap sentence names its direction: 7M° − 5L° is the store's own
        # comparison (7M° -> 5L°, to minus from) the other way round
        text = (ROOT / "scripts/u14e/README.md").read_text(encoding="utf-8")
        paragraph = next(p for p in text.split("\n\n")
                         if "M^o - {}^{5}L^o\\) equals" in p)
        shown = [float(sign.replace("−", "-") + number) for sign, number in
                 re.findall(r"([−+])(\d+\.\d+) mEh", paragraph)]
        d = next(c for c in self.store["comparisons"]
                 if c["from"] == "7Mo@6-13" and c["to"] == "5Lo@6-13")
        for mine, theirs in zip(shown, (d["d_e_cas_meh"], d["d_e2_meh"], d["d_total_meh"])):
            self.assertAlmostEqual(mine, -theirs, places=3)
        self.assertEqual(len(shown), 3)


if __name__ == "__main__":
    unittest.main()
