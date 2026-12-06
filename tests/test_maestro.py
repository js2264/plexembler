"""-profile maestro: each step in one of Maestro's QoS and one of its sizes.

A config cannot give a step a label, and nf-core's modules are not edited:
conf/maestro.config names each class's steps instead. A step that no class
names would run on the default QoS, and a name that no step has would hide a
step renamed. The classes come after conf/base.config's sizes and before
conf/modules.config's blocks, which a config of your own merges into: so that
yours overrides them.
"""

import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
MAESTRO = ROOT / "conf" / "maestro.config"
QOS = {"queue", "time", "clusterOptions"}
SIZE = {"cpus", "memory"}
MOUNT = '${TMPDIR:+-B "$TMPDIR"}'

pytestmark = pytest.mark.skipif(
    not MAESTRO.exists(), reason="the pipeline is not in the sdist"
)


def _read(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def _processes() -> dict[str, str]:
    """Each module's process, by its name: its module's main.nf."""
    processes = {}
    for main in ROOT.glob("modules/**/main.nf"):
        text = _read(main)
        for name in re.findall(r"^process\s+(\w+)", text, re.M):
            processes[name] = text
    return processes


def _steps() -> dict[str, str]:
    """Each process the pipeline includes, by the name a selector matches (its
    alias): its process."""
    processes = _processes()
    scripts = [
        ROOT / "main.nf",
        *ROOT.glob("workflows/*.nf"),
        *ROOT.glob("subworkflows/**/main.nf"),
    ]
    steps = {}
    for script in scripts:
        includes = r"include\s*\{([^}]*)\}\s*from\s*['\"][^'\"]*modules/"
        for names in re.findall(includes, _read(script)):
            for name in names.split(";"):
                process, _, alias = name.partition(" as ")
                if process.strip() in processes:
                    steps[alias.strip() or process.strip()] = process.strip()
    return steps


def _blocks() -> list[tuple[str, set[str], str]]:
    """conf/maestro.config's withName blocks: their pattern, settings and body."""
    found = re.findall(
        r"^    withName:\s*(?:'''(.*?)'''|'([^']*)')\s*\{\n(.*?)^    \}",
        _read(MAESTRO),
        re.M | re.S,
    )
    return [
        (multiline or single, set(re.findall(r"^\s*(\w+)\s*=", body, re.M)), body)
        for multiline, single, body in found
    ]


def _matches(pattern: str, step: str) -> bool:
    # As Nextflow matches a selector, the whole name; Python reads (?x) as Java
    # does, its spaces and # comments ignored.
    return re.fullmatch(pattern, step) is not None


def _names(pattern: str) -> list[str]:
    """The names a selector lists, between its |."""
    plain = re.sub(r"#.*", "", pattern.removeprefix("(?x)"))
    return [name.strip() for name in plain.split("|")]


def test_every_step_is_in_one_qos_and_one_size():
    steps = _steps()
    assert len(steps) > 100, "the pipeline's includes were not read"
    blocks = _blocks()
    for kind, settings in [("QoS", QOS), ("size", SIZE)]:
        patterns = [pattern for pattern, sets, _ in blocks if sets & settings]
        wrong = {
            step: count
            for step in sorted(steps)
            if (count := sum(_matches(pattern, step) for pattern in patterns)) != 1
        }
        assert not wrong, f"in no {kind} or in several, conf/maestro.config: {wrong}"


def test_every_name_is_a_step():
    steps = _steps()
    stale = [
        name
        for pattern, _, _ in _blocks()
        for name in _names(pattern)
        if not any(_matches(name, step) for step in steps)
    ]
    assert not stale, f"conf/maestro.config names no step the pipeline has: {stale}"


def test_a_class_sets_a_qos_or_a_size():
    for pattern, settings, _ in _blocks():
        # The indexes' memory comes from their modules: their CPUs alone.
        assert settings in (QOS, SIZE, {"cpus"}), pattern


def test_the_indexes_keep_their_modules_memory():
    # bwa-mem2's and bwa's modules size the memory of their index from the genome.
    for step in ["BWAMEM2_INDEX", "BWAMEM2_INDEX_GENOME", "BWA_INDEX"]:
        for pattern, settings, _ in _blocks():
            if _matches(pattern, step):
                assert "memory" not in settings, step


def test_bwamem2s_index_sizes_a_gzipped_genome_by_its_name():
    # 280 MB for every 10 MB of FASTA, four times as much gzipped: nf-core's
    # module asked whether `fasta` ends with "gz", which Path's endsWith
    # compares with the whole name, so a gzipped genome got a quarter of the
    # memory bwa-mem2 needs (modules/nf-core/bwamem2/index/bwamem2-index.diff).
    # A species' contigs, 23 Mb gzipped, got 280 MB, then 560 MB, and bwa-mem2
    # peaks at 549 MB there: killed twice, exit status 137.
    module = ROOT / "modules" / "nf-core" / "bwamem2" / "index" / "main.nf"
    memory = re.search(r"^\s*memory\s*\{(.*)\}\s*$", _read(module), re.M)
    assert memory, "bwa-mem2's index no longer sizes its memory from the genome"
    assert 'fasta.name.endsWith("gz")' in memory[1]
    assert "fasta.endsWith(" not in memory[1]


def test_trnascanse_starts_on_normal():
    # A minute on genomes of 23 and 34 Mb, more than fast's 2 h on a Morchella's
    # of 52: tRNAscan-SE starts with normal's 24 h, rather than after 2 h lost.
    qos = [
        body
        for pattern, settings, body in _blocks()
        if settings & QOS and _matches(pattern, "TRNASCANSE")
    ]
    assert len(qos) == 1
    assert re.search(r"^\s*time\s*=\s*\{\s*1\.d\s*\}\s*$", qos[0], re.M)
    assert "'--qos normal'" in qos[0]
    assert "--qos fast" not in qos[0]


def test_chopper_keeps_one_cpu():
    # On several, chopper writes its reads in another order, which Flye
    # assembles otherwise (test_reproducible.py): on one, on a retry too.
    sizes = [
        body
        for pattern, settings, body in _blocks()
        if "cpus" in settings and _matches(pattern, "CHOPPER")
    ]
    assert len(sizes) == 1
    assert re.search(r"^\s*cpus\s*=\s*\{\s*1\s*\}\s*$", sizes[0], re.M)


def test_a_gpu_step_asks_for_a_gpu():
    # With -profile gpu (conf/base.config's accelerator): Nextflow's SLURM
    # executor asks for no GPU, and this profile's runOptions replace gpu's --nv.
    processes = _processes()
    gpu = [
        step
        for step, process in _steps().items()
        if re.search(r"^\s*label\s+'process_gpu'", processes[process], re.M)
    ]
    assert gpu, "no step has the label process_gpu"
    for step in gpu:
        qos = [
            body
            for pattern, settings, body in _blocks()
            if settings & QOS and _matches(pattern, step)
        ]
        assert len(qos) == 1, step
        assert "task.accelerator ? 'gpu' :" in qos[0], step
        assert "--gres=gpu:1" in qos[0], step
    label = re.search(
        r"^    withLabel:\s*'process_gpu'\s*\{\n(.*?)^    \}",
        _read(MAESTRO),
        re.M | re.S,
    )
    assert label, "conf/maestro.config gives the GPU's steps no --nv"
    assert "task.accelerator ? '--nv'" in label[1]


def test_your_config_overrides_the_classes():
    # A block read later overrides one read before, and a block of yours by a
    # step's name merges into the first block of that name: conf/modules.config's,
    # read after the classes, and none of conf/base.config's, read before them.
    text = _read(ROOT / "nextflow.config")
    maestro = text.index("includeConfig 'conf/maestro.config'")
    assert text.index("includeConfig 'conf/base.config'") < maestro
    assert text.index("/nfcore_custom.config") < maestro
    assert maestro < text.index("includeConfig 'conf/modules.config'")
    names = re.findall(r"withName:\s*'([^']*)'", _read(ROOT / "conf" / "base.config"))
    assert names
    alone = [name for name in names if re.fullmatch(r"\w+", name)]
    assert not alone, f"conf/base.config names steps alone, not '(FLYE)': {alone}"


def test_maestro_runs_apptainer_with_tmpdir_mounted():
    # nf-core's maestro profile, read before this one, turns Singularity on.
    text = _read(MAESTRO)
    assert re.search(r"^apptainer\.enabled\s*=\s*true$", text, re.M)
    assert re.search(r"^singularity\.enabled\s*=\s*false$", text, re.M)
    settings = dict(re.findall(r"^(\w+\.\w+)\s*=\s*'(.*)'\s*$", text, re.M))
    assert MOUNT in settings["apptainer.runOptions"]
