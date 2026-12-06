"""What the pipeline's config gives each step's container.

Nextflow starts each step's container with an emptied environment, TMP and
TMPDIR alone kept, and mounts no TMPDIR: on Maestro's nodes, BUSCO_DOWNLOAD
could not reach its proxy, and LRGE found no /local/scratch/tmp. nextflow.config
passes the proxy and mounts TMPDIR, at its top level, which every profile's
runOptions replace: gpu's keep the mount. Docker's default runOptions are there
too, so that no container profile replaces gpu's, whatever -profile's order.

MFannot's image takes the machine for its own: its module gives it the task's
folder as its /tmp, under Apptainer and Singularity, the task's CPUs as the
machine's processors, and each hmmsearch one thread. tRNAscan-SE works in the
TMPDIR it is given: its module gives it the task's folder.
"""

import re
import shutil
import subprocess
import textwrap
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "nextflow.config"
MFANNOT = ROOT / "modules" / "local" / "mfannot" / "main.nf"
TRNASCANSE = ROOT / "modules" / "nf-core" / "trnascanse" / "main.nf"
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


def test_no_container_profile_replaces_gpus_docker_options():
    # -profile gpu,docker lost --gpus all when the docker profile set its own.
    user = "-u $(id -u):$(id -g)"
    assert _settings(_top_level())["docker.runOptions"] == user
    assert "docker.runOptions" not in _settings(_profile("docker"))
    for name, option in [("gpu", "--gpus all"), ("emulate_amd64", "--platform")]:
        options = _settings(_profile(name))["docker.runOptions"]
        assert options.startswith(user)
        assert option in options


def test_mfannot_works_in_its_tasks_folder():
    # MFannot and the programs it calls work in /tmp/<program>.<its PID>, the
    # same PID from one task to the next in the PID namespace Nextflow gives
    # each: under Apptainer and Singularity, whose /tmp is the node's, two
    # tasks on a node at once shared their folders, and one stopped or wrote a
    # wrong annotation. Docker and Podman give each container a /tmp of its own.
    text = MFANNOT.read_text(encoding="utf-8")
    options = re.search(r"^\s*containerOptions (.*)$", text, re.M)
    assert options, "MFANNOT sets no containerOptions"
    tmp = """'-B "$NXF_TASK_WORKDIR:/tmp"'"""
    assert "['docker', 'podman'] ? '--user 0:0'" in options[1]
    assert f"['apptainer', 'singularity'] ? {tmp}" in options[1]


def test_mfannot_counts_its_tasks_cpus(tmp_path):
    # MFannot and RNAfinder run as many searches at once as `grep processor
    # /proc/cpuinfo` lists processors, the node's: the module's grep, first on
    # their PATH, lists the task's CPUs, in lines their pattern counts, and
    # hands every other search to grep. With none counted, MFannot would wait
    # for searches it never starts.
    text = MFANNOT.read_text(encoding="utf-8")
    found = re.search(r"<<'END_GREP'\n(.*?)^\s*END_GREP$", text, re.M | re.S)
    assert found, "MFANNOT writes no grep of its own"
    script = textwrap.dedent(found[1]).replace("${task.cpus}", "3")
    # The image's grep is /bin/grep; macOS has its own in /usr/bin alone.
    assert "exec /bin/grep " in script
    script = script.replace("/bin/grep", shutil.which("grep") or "/bin/grep")
    grep = tmp_path / "grep"
    grep.write_text(script.replace("\\$", "$"), encoding="utf-8")
    grep.chmod(0o755)

    def run(*arguments: str) -> list[str]:
        done = subprocess.run(
            [str(grep), *arguments], check=True, capture_output=True, text=True
        )
        return done.stdout.splitlines()

    processors = run("processor", "/proc/cpuinfo")
    assert len(processors) == 3
    # MFannot's and RNAfinder's pattern, `m/^processor\s*:\s*\d+$/`.
    assert all(re.fullmatch(r"processor\s*:\s*\d+", line) for line in processors)
    other = tmp_path / "other.txt"
    other.write_text("processor\nmemory\nprocessor : 0\n", encoding="utf-8")
    assert run("-c", "processor", str(other)) == ["2"]


def test_mfannot_runs_each_hmmsearch_on_one_thread():
    # MFannot calls hmmsearch without --cpu, and HMMER 3.1b2's hmmsearch then
    # starts as many threads as the machine has CPUs, unless HMMER_NCPU sets
    # them: on a node of 96 CPUs, a task of one CPU took 8.3 GB, 0.5 with this.
    text = MFANNOT.read_text(encoding="utf-8")
    script = text[text.index("script:") : text.index("stub:")]
    assert re.search(r"^\s*export HMMER_NCPU=1$", script, re.M)


def test_trnascanse_works_in_its_tasks_folder():
    # tRNAscan-SE takes TMPDIR over its configuration's temp_dir, and names its
    # temporary files after its PID, the same from one task to the next in the
    # PID namespace Nextflow gives each: in the node's TMPDIR, which Apptainer
    # and Singularity get, a task that found another's file asked, with no one
    # to answer, whether to overwrite it, until its time limit (2 h on Maestro).
    text = TRNASCANSE.read_text(encoding="utf-8")
    script = text[text.index("script:") : text.index("stub:")]
    tmpdir = re.search(r"^\s*export TMPDIR=\\\$PWD$", script, re.M)
    assert tmpdir, "tRNAscan-SE works in the node's TMPDIR"
    assert tmpdir.start() < script.index("tRNAscan-SE \\\\")
    # A change to nf-core's module is nf-core modules patch's (AGENTS.md).
    patch = TRNASCANSE.with_name("trnascanse.diff").read_text(encoding="utf-8")
    assert "\n+    export TMPDIR=\\$PWD\n" in patch
