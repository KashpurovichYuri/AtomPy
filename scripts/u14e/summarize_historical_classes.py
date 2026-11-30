"""Summarize *archived* U14e NEVPT2 class traces without doing new quantum chemistry.

This intentionally reads one specific historical text-log format. It never
represents parsed values as a new calculation; it checks class additivity and
keeps the default versus as-solved pricing policies separate.
"""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path


CLASS_NAMES = ("Sr", "Si", "Sijrs", "Sijr", "Srsi", "Srs", "Sij", "Sir")
WITHOUT_INACTIVE_HOLE = {"Sr", "Srs"}
SECTION_RE = re.compile(r"^\s*---\s+([^:]+):\s+static\s+")
CLASS_RE = re.compile(r"^\s*(Srsi|Sijrs|Sijr|Srs|Sij|Sir|Sr|Si)\s+")
FLOAT_RE = re.compile(r"[-+]?\d+\.\d+")


def parse_archived_classes(text: str) -> list[dict[str, str | float]]:
    """Return energy/norm records from the historical U14e radial-probe log."""
    section: str | None = None
    rows: list[dict[str, str | float]] = []
    seen: set[tuple[str, str]] = set()
    reported_sums: dict[str, tuple[float, float]] = {}
    for number, line in enumerate(text.splitlines(), start=1):
        sec = SECTION_RE.match(line)
        if sec:
            section = sec.group(1).strip()
            continue
        if section is None:
            continue
        match = CLASS_RE.match(line)
        if match:
            cls = match.group(1)
            values = [float(v) for v in FLOAT_RE.findall(line[match.end():])]
            if len(values) != 5:
                raise ValueError(f"line {number}: expected 5 class values, got {values}")
            key = (section, cls)
            if key in seen:
                raise ValueError(f"line {number}: duplicate class {key}")
            seen.add(key)
            norm, default, _delta_default, as_solved, _delta_as_solved = values
            rows.append(
                {
                    "window": section,
                    "class": cls,
                    "group": (
                        "no_inactive_hole" if cls in WITHOUT_INACTIVE_HOLE
                        else "with_inactive_hole"
                    ),
                    "norm": norm,
                    "e2_default_meh": default,
                    "e2_as_solved_meh": as_solved,
                    "source_line": number,
                }
            )
        elif re.match(r"^\s+sum\s+", line):
            values = [float(v) for v in FLOAT_RE.findall(line)]
            if len(values) != 4:
                raise ValueError(f"line {number}: malformed sum {values}")
            reported_sums[section] = (values[0], values[2])
    if not rows:
        raise ValueError("No historical Koopmans-class rows found")
    sections = {str(r["window"]) for r in rows}
    for section in sections:
        found = [r for r in rows if r["window"] == section]
        if {r["class"] for r in found} != set(CLASS_NAMES) or len(found) != 8:
            raise ValueError(f"{section}: incomplete class inventory")
        if section not in reported_sums:
            raise ValueError(f"{section}: missing published sum")
        for column, reference in zip(
            ("e2_default_meh", "e2_as_solved_meh"), reported_sums[section]
        ):
            calculated = sum(float(r[column]) for r in found)
            # Eight energies rounded to 0.0001 mEh.
            if abs(calculated - reference) > 0.001:
                raise ValueError(
                    f"{section}: {column}: class sum {calculated:.5f} "
                    f"does not match published {reference:.5f} mEh"
                )
    return rows


def summarize(rows: list[dict[str, str | float]]) -> list[dict[str, str | float]]:
    """Group the class energies by presence of an inactive-hole index."""
    result: list[dict[str, str | float]] = []
    for window in dict.fromkeys(str(r["window"]) for r in rows):
        for group in ("with_inactive_hole", "no_inactive_hole"):
            subset = [r for r in rows if r["window"] == window and r["group"] == group]
            result.append(
                {
                    "window": window,
                    "group": group,
                    "e2_default_meh": round(sum(float(r["e2_default_meh"]) for r in subset), 4),
                    "e2_as_solved_meh": round(sum(float(r["e2_as_solved_meh"]) for r in subset), 4),
                }
            )
    return result


def save_csv(path: Path, rows: list[dict[str, str | float]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--log", type=Path, default=Path("logs/probe_u14e_e2_radials.log"))
    parser.add_argument("--csv", type=Path, help="optional detailed class CSV output")
    parser.add_argument("--summary-csv", type=Path, help="optional grouped summary CSV output")
    args = parser.parse_args()
    rows = parse_archived_classes(args.log.read_text(encoding="utf-8"))
    groups = summarize(rows)
    if args.csv:
        save_csv(args.csv, rows)
    if args.summary_csv:
        save_csv(args.summary_csv, groups)
    print("ARCHIVED DATA ONLY: no new PySCF calculations were run")
    for r in groups:
        print(
            f"{r['window']:>5}  {r['group']:<20} "
            f"default={r['e2_default_meh']:>10.4f} mEh  "
            f"as_solved={r['e2_as_solved_meh']:>10.4f} mEh"
        )


if __name__ == "__main__":
    main()
