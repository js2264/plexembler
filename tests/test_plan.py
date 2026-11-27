"""The plan's progress, docs/plan.md, counts the plan's boxes.

The tables under ``## Progress`` give each milestone's (``## M<n> · …``) and
each track's (``### T<n> · …``) boxes, ``<ticked> of <all>``: a pull request
that ticks a box, or adds one, without its row fails here.
"""

import re
from pathlib import Path

PLAN = Path(__file__).resolve().parents[1] / "docs" / "plan.md"

#: A milestone's or a track's heading, and its name: ## M1 · Contigs, …
_SECTION = re.compile(r"^#{2,3} ([MT]\d+) · .*$", re.MULTILINE)
#: Any heading of the page's first three levels, which ends a section.
_HEADING = re.compile(r"^#{1,3} ", re.MULTILINE)
#: A row of the progress tables: | M1 · Contigs, per species | 8 of 8 | …
_ROW = re.compile(r"^\| ([MT]\d+) · [^|]*\| (\d+) of (\d+) \|", re.MULTILINE)


def boxes(text: str) -> dict[str, tuple[int, int]]:
    """Each milestone's and track's boxes: those ticked, and all of them."""
    found = {}
    for match in _SECTION.finditer(text):
        rest = text[match.end() :]
        end = _HEADING.search(rest)
        body = rest[: end.start()] if end else rest
        ticked = len(re.findall(r"^- \[x\]", body, flags=re.MULTILINE))
        open_ = len(re.findall(r"^- \[ \]", body, flags=re.MULTILINE))
        found[match[1]] = (ticked, ticked + open_)
    return found


def test_the_progress_tables_count_the_boxes():
    text = PLAN.read_text(encoding="utf-8")
    progress = text.split("\n## Progress\n", 1)[1].split("\n## ", 1)[0]
    table = {name: (int(done), int(every)) for name, done, every in _ROW.findall(progress)}  # fmt: skip
    counted = boxes(text)
    assert set(table) == set(counted), (
        "the progress tables name every milestone and track"
    )
    wrong = [
        f"{name}: the table says {table[name][0]} of {table[name][1]}, "
        f"the plan has {counted[name][0]} of {counted[name][1]}"
        for name in counted
        if table[name] != counted[name]
    ]
    assert not wrong, "docs/plan.md's progress: " + "; ".join(wrong)


def test_a_section_ends_at_the_next_heading():
    text = (
        "## M1 · One\n- [x] a\n- [ ] b\n## Tracks\n- [x] not M1's\n"
        "### T1 · Two\n- [x] c\n"
    )
    assert boxes(text) == {"M1": (1, 2), "T1": (1, 1)}
