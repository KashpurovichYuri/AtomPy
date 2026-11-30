"""Offline reproducibility of retained NEVPT2 class sums (no PySCF needed)."""

import importlib.util
from pathlib import Path

import pytest

pytestmark = pytest.mark.fast
ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "scripts/u14e/summarize_historical_classes.py"
LOG = ROOT / "logs/probe_u14e_e2_radials.log"
_spec = importlib.util.spec_from_file_location("summarize_historical_classes", SOURCE)
_module = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_module)


def test_baseline_is_six_inactive_hole_and_two_no_inactive_hole_classes():
    rows = _module.parse_archived_classes(LOG.read_text(encoding="utf-8"))
    base = [r for r in rows if r["window"] == "base"]
    assert len(base) == 8
    groups = {r["group"]: r for r in _module.summarize(rows) if r["window"] == "base"}
    assert groups["with_inactive_hole"]["e2_default_meh"] == pytest.approx(-334.2978)
    assert groups["no_inactive_hole"]["e2_default_meh"] == pytest.approx(-8.4205)
    assert sum(float(r["e2_default_meh"]) for r in base) == pytest.approx(-342.7183, abs=1e-3)


def test_both_policies_distinct_for_7p():
    rows = _module.parse_archived_classes(LOG.read_text(encoding="utf-8"))
    included = [r for r in rows if r["window"] == "7p"]
    assert sum(float(r["e2_default_meh"]) for r in included) == pytest.approx(-343.1608, abs=1e-3)
    assert sum(float(r["e2_as_solved_meh"]) for r in included) == pytest.approx(-343.8545, abs=1e-3)


def test_incomplete_class_is_rejected():
    log = LOG.read_text(encoding="utf-8")
    bad = "\n".join(line for line in log.splitlines() if not line.lstrip().startswith("Sijrs "))
    with pytest.raises(ValueError, match="incomplete class inventory"):
        _module.parse_archived_classes(bad)
