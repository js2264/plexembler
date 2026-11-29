"""The pipeline's typed parameters, in step with its schema.

Nextflow passes a value given on the command line as text unless the params
block of main.nf types its parameter: there, every number and boolean of
nextflow_schema.json has the schema's type, and a parameter whose default in
nextflow.config is null is nullable (`Float?`), so typing makes none required.
"""

import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / "main.nf"
#: The schema's types, as Nextflow names them.
TYPES = {"integer": "Integer", "number": "Float", "boolean": "Boolean"}

pytestmark = pytest.mark.skipif(
    not MAIN.exists(), reason="the pipeline is not in the sdist"
)


def _block(path: Path) -> str:
    """The body of a file's top-level params block."""
    found = re.search(
        r"^params \{\n(.*?)^\}", path.read_text(encoding="utf-8"), re.M | re.S
    )
    assert found, f"{path.name} has no params block"
    return found[1]


def _schema_types() -> dict[str, str]:
    schema = json.loads((ROOT / "nextflow_schema.json").read_text(encoding="utf-8"))
    found = {}
    for group in schema["$defs"].values():
        for name, prop in group.get("properties", {}).items():
            if isinstance(prop.get("type"), str) and prop["type"] in TYPES:
                found[name] = TYPES[prop["type"]]
    return found


def _typed() -> dict[str, str]:
    """main.nf's typed parameters, and their types (`Float?` when nullable)."""
    return dict(re.findall(r"^\s*(\w+):\s*(\w+\??)\s*$", _block(MAIN), re.M))


def _defaults() -> dict[str, str]:
    """nextflow.config's parameters, and their defaults as written."""
    pairs = re.findall(
        r"^\s*(\w+)\s*=\s*([^/\n]+)", _block(ROOT / "nextflow.config"), re.M
    )
    return {name: value.strip() for name, value in pairs}


def test_every_number_and_boolean_is_typed():
    typed = {name: kind.rstrip("?") for name, kind in _typed().items()}
    assert typed == _schema_types()


def test_a_parameter_is_nullable_when_its_default_is_null():
    defaults = _defaults()
    for name, kind in _typed().items():
        assert name in defaults, f"{name}: no default in nextflow.config"
        nullable = kind.endswith("?")
        assert nullable == (defaults[name] == "null"), (
            f"{name}: {kind}, default {defaults[name]}"
        )
