"""The release's versions: pyproject.toml's [tool.bumpversion].

A release is X.Y.Z, a release candidate X.Y.ZrcN (docs/contributing.md): PEP
440's form, the one the wheel, its tag and `plexembler run`'s ``-r v<version>``
share. A release candidate writes its version wherever a release does, but
leaves the changelog's Unreleased entries to the release to come.
"""

import os
import shutil
import subprocess
from pathlib import Path

import pytest
from packaging.version import Version

pytest.importorskip("bumpversion")
from bumpversion.config import get_configuration
from bumpversion.context import get_context

ROOT = Path(__file__).resolve().parents[1]
#: The files a bump writes, beside pyproject.toml (its [[tool.bumpversion.files]]).
VERSIONED = [
    "uv.lock",
    "nextflow.config",
    "zensical.toml",
    "docs/changelog.md",
    "CITATION.cff",
    *(
        str(path.relative_to(ROOT))
        for path in sorted(ROOT.glob("modules/local/plexembler/*/environment.yml"))
    ),
]


@pytest.fixture(scope="module")
def config():
    return get_configuration(ROOT / "pyproject.toml")


def _written(config, version) -> str:
    return config.version_config.serialize(version, get_context(config))


@pytest.mark.parametrize("version", ["0.5.0", "0.5.0rc1", "1.12.3rc10"])
def test_a_release_and_a_candidate_are_read_and_written_back(config, version):
    assert _written(config, config.version_config.parse(version)) == version
    assert str(Version(version)) == version, "PEP 440's form, the wheel's"


@pytest.mark.parametrize(
    "version", ["0.6.0-rc1", "0.6.0rc", "0.6.0rc1.post1", "v0.6.0", "0.6"]
)
def test_another_form_is_refused_not_cut_short(config, version):
    # Unanchored, 0.6.0-rc1 was read as 0.6.0: a release where a candidate was meant.
    assert config.version_config.parse(version) is None


@pytest.mark.parametrize(
    ("version", "part", "expected"),
    [
        ("0.5.0rc1", "rc", "0.5.0rc2"),
        ("0.5.0", "minor", "0.6.0"),
        ("0.5.0", "patch", "0.5.1"),
        ("0.6.0rc2", "minor", "0.7.0"),
    ],
)
def test_the_bumps(config, version, part, expected):
    assert _written(config, config.version_config.parse(version).bump(part)) == expected


def test_a_candidate_leaves_the_changelog_alone(config):
    changelog = [rule for rule in config.files if rule.filename == "docs/changelog.md"]
    others = [rule for rule in config.files if rule.filename != "docs/changelog.md"]
    assert changelog and all("rc" in rule.exclude_bumps for rule in changelog)
    assert all(
        {"minor", "patch"} <= set(rule.include_bumps) - set(rule.exclude_bumps)
        for rule in changelog
    ), "a release writes its changelog section"
    assert others and all(
        "rc" in rule.include_bumps and "rc" not in rule.exclude_bumps for rule in others
    ), "a candidate writes its version everywhere else"


def _isolated() -> dict[str, str]:
    """The environment of git's and bump-my-version's commits: no user's config."""
    return {
        **os.environ,
        "GIT_CONFIG_GLOBAL": os.devnull,
        "GIT_CONFIG_NOSYSTEM": "1",
        "GIT_AUTHOR_NAME": "test",
        "GIT_AUTHOR_EMAIL": "test@example.org",
        "GIT_COMMITTER_NAME": "test",
        "GIT_COMMITTER_EMAIL": "test@example.org",
    }


def _run(folder: Path, *command: str) -> str:
    done = subprocess.run(
        command, cwd=folder, env=_isolated(), check=True, capture_output=True, text=True
    )
    return done.stdout


@pytest.mark.skipif(
    not shutil.which("bump-my-version") or not shutil.which("git"),
    reason="bump-my-version or git is not installed",
)
@pytest.mark.skipif(
    not all((ROOT / name).exists() for name in VERSIONED),
    reason="the versioned files are not all here (an sdist)",
)
def test_the_documented_commands(tmp_path):
    """contributing.md's commands: two candidates, then their release."""
    for name in ["pyproject.toml", *VERSIONED]:
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT / name, tmp_path / name)
    _run(tmp_path, "git", "init", "--quiet")
    _run(tmp_path, "git", "add", ".")
    _run(tmp_path, "git", "commit", "--quiet", "--no-verify", "-m", "the checkout")
    # The checkout may be at any version, a candidate's among them: on the
    # commit of v0.5.0rc1, `bump rc --new-version 0.5.0rc1` would change
    # nothing. The scratch repository starts from a release of its own.
    _run(tmp_path, "bump-my-version", "bump", "--new-version", "0.4.0")
    changelog = (tmp_path / "docs" / "changelog.md").read_text(encoding="utf-8")

    def tags() -> list[str]:
        return _run(tmp_path, "git", "tag", "--points-at", "HEAD").split()

    _run(tmp_path, "bump-my-version", "bump", "rc", "--new-version", "0.5.0rc1")
    assert tags() == ["v0.5.0rc1"]
    _run(tmp_path, "bump-my-version", "bump", "rc")
    assert tags() == ["v0.5.0rc2"]
    assert "plexembler@v0.5.0rc2" in (
        tmp_path / "modules" / "local" / "plexembler" / "split" / "environment.yml"
    ).read_text(encoding="utf-8")
    assert "    version         = '0.5.0rc2'" in (
        tmp_path / "nextflow.config"
    ).read_text(encoding="utf-8")
    assert (tmp_path / "docs" / "changelog.md").read_text(encoding="utf-8") == changelog

    _run(tmp_path, "bump-my-version", "bump", "--new-version", "0.5.0")
    assert (
        _run(tmp_path, "git", "log", "-1", "--format=%s").strip()
        == "chore(release): v0.5.0"
    )
    assert tags() == ["v0.5.0"]
    released = (tmp_path / "docs" / "changelog.md").read_text(encoding="utf-8")
    assert "## Unreleased\n\n## [0.5.0] - " in released
