"""Dependency-free checks; run with python -m unittest discover -s tests/offline."""

import copy
import importlib.util
from pathlib import Path
import unittest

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


if __name__ == "__main__":
    unittest.main()
