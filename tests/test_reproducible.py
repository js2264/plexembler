"""The pipeline's steps make the same results from the same data, run after run.

A step that writes its records in the order its threads finish them changes
the next step's input from run to run: chopper on several threads wrote the
benchmark's reads in another order each time, and Flye, given the same reads
in another order, assembled them otherwise. Such a step runs on one CPU.
"""

import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "conf" / "base.config"

pytestmark = pytest.mark.skipif(
    not BASE.exists(), reason="the pipeline is not in the sdist"
)


def _cpus(process: str) -> str:
    """The CPUs conf/base.config gives a process by its name alone, '(CHOPPER)'."""
    text = BASE.read_text(encoding="utf-8")
    opening = re.escape(f"withName: '({process})'") + r" \{"
    block = re.search(opening + r"(.*?)\n    \}", text, re.S)
    assert block, f"conf/base.config has no block of its own for {process}"
    cpus = re.search(r"cpus\s*=\s*\{\s*(\d+)\s*\}", block[1])
    assert cpus, f"{process}'s block gives no cpus"
    return cpus[1]


def test_the_reads_keep_their_order_before_the_assembly():
    assert _cpus("CHOPPER") == "1"
