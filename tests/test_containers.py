"""What the pipeline's config gives Apptainer's and Singularity's containers.

Nextflow starts each step's container with an emptied environment, TMP and
TMPDIR alone kept, and mounts no TMPDIR: on Maestro's nodes, BUSCO_DOWNLOAD
could not reach its proxy, and LRGE found no /local/scratch/tmp. nextflow.config
passes the proxy and mounts TMPDIR, at its top level, which every profile's
runOptions replace: gpu's keep the mount.
"""

import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "nextflow.config"
PROXY = {
    "http_proxy",
    "https_proxy",
    "HTTP_PROXY",
    "HTTPS_PROXY",
    "no_proxy",
    "NO_PROXY",
}
MOUNT = '${TMPDIR:+-B "$TMPDIR"}'

pytestmark = pytest.mark.skipif(
    not CONFIG.exists(), reason="the pipeline is not in the sdist"
)


def _settings(text: str) -> dict[str, str]:
    """`engine.option = 'value'` lines, by `engine.option`."""
    return dict(re.findall(r"^\s*(\w+\.\w+)\s*=\s*'(.*)'\s*$", text, re.M))


def _top_level() -> str:
    """nextflow.config without its profiles block."""
    text = CONFIG.read_text(encoding="utf-8")
    return re.sub(r"^profiles \{\n.*?^\}\n", "", text, flags=re.M | re.S)


def _profile(name: str) -> str:
    text = CONFIG.read_text(encoding="utf-8")
    # Concatenated, not an f-string: nf-core's lint takes doubled braces for
    # a template's leftovers (template_strings).
    pattern = r"^    " + re.escape(name) + r" \{\n(.*?)^    \}"
    found = re.search(pattern, text, re.M | re.S)
    assert found, f"nextflow.config has no {name} profile"
    return found[1]


@pytest.mark.parametrize("engine", ["apptainer", "singularity"])
def test_containers_get_the_proxy_and_tmpdir(engine):
    settings = _settings(_top_level())
    assert set(settings[f"{engine}.envWhitelist"].split(",")) == PROXY
    assert MOUNT in settings[f"{engine}.runOptions"]


@pytest.mark.parametrize("engine", ["apptainer", "singularity"])
def test_no_container_profile_replaces_the_mount(engine):
    # Profiles apply in -profile's order: one setting runOptions would replace
    # gpu's --nv, or the mount, depending on it.
    for name in ["apptainer", "singularity"]:
        assert f"{engine}.runOptions" not in _settings(_profile(name))
    gpu = _settings(_profile("gpu"))[f"{engine}.runOptions"]
    assert "--nv" in gpu.split()
    assert MOUNT in gpu
