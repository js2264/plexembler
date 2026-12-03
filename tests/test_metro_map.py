"""The README's metro map is its generator's.

docs/assets/metro_map.py writes docs/assets/metro_map.svg: a station added to
it, or a line moved, without the map written again
(``python docs/assets/metro_map.py``) fails here.
"""

import importlib.util
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from types import ModuleType

ROOT = Path(__file__).resolve().parents[1]
MAP = ROOT / "docs" / "assets" / "metro_map.svg"
SVG = "{http://www.w3.org/2000/svg}"


def generator() -> ModuleType:
    """docs/assets/metro_map.py, which is not a module of the package."""
    name = "plexembler_metro_map"
    spec = importlib.util.spec_from_file_location(name, MAP.with_suffix(".py"))
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    # Its dataclasses look their module up while it runs.
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def test_the_map_is_the_generators():
    written = MAP.read_text(encoding="utf-8")
    assert written == generator().svg(), "python docs/assets/metro_map.py"


def test_the_map_is_an_svg_with_its_title():
    root = ET.parse(MAP).getroot()
    assert root.tag == f"{SVG}svg"
    assert root.findtext(f"{SVG}title") == "plexembler's metro map"


def test_the_map_is_on_its_own_card():
    """Its lines and labels stand on its own white, on a light page or a dark one."""
    root = ET.parse(MAP).getroot()
    paper = root.find(f"{SVG}rect[@class='paper']")
    assert paper is not None, "the map's card, before every section"
    assert float(paper.get("width", 0)) >= float(root.get("width", 0)) - 2
    assert float(paper.get("height", 0)) >= float(root.get("height", 0)) - 2


def test_the_readme_shows_one_map():
    """A <picture> picks by the system's colour scheme, not by GitHub's theme."""
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    assert 'src="docs/assets/metro_map.svg"' in readme
    assert "prefers-color-scheme" not in readme


def test_the_generator_writes_the_map(tmp_path: Path):
    generator().main(tmp_path)
    assert [path.name for path in tmp_path.iterdir()] == ["metro_map.svg"]
