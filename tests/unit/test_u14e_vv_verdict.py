"""The verdict ledger (scripts/u14e/vv/verdict.py): a check gates and
a note does not, a notes-only ledger has no verdict (``report`` refuses
it, ``dump`` prints it), and a worker's rows are adopted as they are."""

import pytest

from vv.verdict import Verdict

pytestmark = pytest.mark.fast


def test_a_check_gates_and_a_note_does_not(capsys):
    v = Verdict()
    assert not v.gated
    v.note("the reading", "0.64 of the added columns kept their l")
    assert not v.gated
    with pytest.raises(ValueError, match="no assertion"):
        v.report()                       # no verdict without a check
    v.check("the gate", True, "holds")
    v.check("the other gate", False, "fails")
    assert v.gated and v.report() is False
    out = capsys.readouterr().out
    assert "[FAIL] the other gate: fails" in out
    assert "1/2 assertions hold" in out        # one holds, one fails: not green


def test_a_notes_only_ledger_is_dumped_without_a_verdict(capsys):
    v = Verdict()
    v.note("the reading", "measured")
    v.dump()
    out = capsys.readouterr().out
    assert "REPORT  the reading" in out
    assert "ledger (notes only -- no verdict)" in out
    assert "assertions hold" not in out


def test_a_workers_rows_are_adopted_as_they_are(capsys):
    parent, worker = Verdict(), Verdict()
    worker.check("the worker's gate", True, "holds")
    worker.note("the worker's reading", "measured")
    capsys.readouterr()
    parent.adopt(worker.rows)
    assert parent.gated and parent.rows == worker.rows
    assert capsys.readouterr().out == ""     # nothing is printed on adoption
