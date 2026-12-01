"""Dependency-free checks; run with python -m unittest discover -s tests/offline."""

import copy
import importlib.util
from pathlib import Path
import unittest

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


class HistoricalCorrelationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.store, cls.states, cls.hash = audit.load_checked()

    def test_records_and_provenance(self):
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
        for row in rows:
            self.assertAlmostEqual(row["delta_due_to_norm_meh"] + row["delta_due_to_ratio_meh"], row["delta_e_meh"], places=9)

    def test_term_gap_sign(self):
        a, b = self.states["5Lo@6-13"], self.states["7Mo@6-13"]
        self.assertAlmostEqual(b["total_term_meh"] - a["total_term_meh"], 33.93023048824945, places=6)
        report, _ = audit.render(self.store, self.states, self.hash)
        self.assertIn("⁷M° − ⁵L°, both CAS(6,13)", report)
        self.assertIn("+33.930", report)
        # the archived convention is named where it is used
        self.assertIn("root-0 E_CAS + term-mean E2 (the archived convention)", report)

    def test_rejects_bad_class_sum(self):
        temp = copy.deepcopy(self.store)
        temp["records"][0]["classes_meh"]["Sr"] += 1
        import json
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "test.json"
            p.write_text(json.dumps(temp))
            with self.assertRaisesRegex(ValueError, "class-sum mismatch"):
                audit.load_checked(p)

    def test_rejects_mixed_policy(self):
        temp = copy.deepcopy(self.store)
        next(r for r in temp["records"] if r["state"] == "7Mo@6-13")["partition_policy"] = "default"
        import json
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "test.json"
            p.write_text(json.dumps(temp))
            with self.assertRaisesRegex(ValueError, "incompatible runs.*partition_policy"):
                audit.load_checked(p)

    def test_rejects_a_foreign_code_in_the_comparison(self):
        # one of the three compared records names another code
        temp = copy.deepcopy(self.store)
        next(r for r in temp["records"] if r["state"] == "7Mo@6-13")["code_digest"] = "abc"
        import json
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "test.json"
            p.write_text(json.dumps(temp))
            with self.assertRaisesRegex(ValueError, "incompatible runs.*code_digest"):
                audit.load_checked(p)

    def test_schema_two_store_reads_under_its_own_convention(self):
        # a schema-2 copy: the energies named by their readout convention,
        # an exactly degenerate CAS term (mean = root 0); the class table is
        # the archived one, so are the term totals, and the report names the
        # convention it shows
        temp = copy.deepcopy(self.store)
        for r in temp["records"]:
            r["e_cas_root0_meh"] = r.pop("e_cas_meh")
            r["e_cas_term_mean_meh"] = (None if r["e2_term_mean_meh"] is None
                                        else r["e_cas_root0_meh"])
            r["total_term_mean_meh"] = (None if r.pop("total_term_meh") is None
                                        else r["e_cas_term_mean_meh"]
                                        + r["e2_term_mean_meh"])
            r["code_digest"] = "one-code"
        temp["meta"]["run_digest"] = temp["meta"].pop("run_hash")
        import json
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "schema2.json"
            p.write_text(json.dumps(temp))
            store, states, _ = audit.load_checked(p)
            # the totals must be the per-root means: another sum is refused
            bad = copy.deepcopy(temp)
            next(r for r in bad["records"] if r["state"] == "7Mo@6-13")["total_term_mean_meh"] += 1e-3
            p.write_text(json.dumps(bad))
            with self.assertRaisesRegex(ValueError, "term total-energy mismatch"):
                audit.load_checked(p)
        a, b = states["5Lo@6-13"], states["7Mo@6-13"]
        self.assertEqual(a["e_cas_meh"], self.states["5Lo@6-13"]["e_cas_meh"])
        self.assertAlmostEqual(sum(x["delta_e_meh"] for x in audit.class_deltas(a, b)),
                               -51.15315536939181, places=8)
        self.assertAlmostEqual(b["total_term_meh"] - a["total_term_meh"], 33.93023048824945, places=6)
        report, _ = audit.render(store, states, self.hash)
        self.assertIn("Δtotal = the term mean of the per-root totals", report)
        self.assertNotIn("the archived convention", report)

    def test_the_readme_gap_row_agrees_with_the_store(self):
        # a gap table's label names its direction: 5L° minus 7M° is the
        # store's own comparison (to minus from), sign for sign
        readme = (ROOT / "scripts/u14e/README.md").read_text(encoding="utf-8")
        row = next(line for line in readme.splitlines()
                   if line.startswith("| ⁵L° − ⁷M° |"))
        cells = [c.strip() for c in row.strip("|").split("|")][2:]
        meh = [float(c.split(" / ")[0].replace("−", "-")) for c in cells]
        d = next(c for c in self.store["comparisons"]
                 if c["from"] == "7Mo@6-13" and c["to"] == "5Lo@6-13")
        for shown, stored in zip(meh, (d["d_e_cas_meh"], d["d_e2_meh"], d["d_total_meh"])):
            self.assertAlmostEqual(shown, stored, places=3)
        assert meh[0] > 0 and meh[1] < 0        # the septet is the lower CAS state


if __name__ == "__main__":
    unittest.main()
