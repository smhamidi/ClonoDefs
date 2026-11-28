import hashlib
import io
import tarfile
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import pytest

from clonodefs import cli, muscle
from clonodefs.config import Config, InputConfig, TreeConfig


def test_muscle_installation_verifies_downloads_and_can_be_retried(
    tmp_path, monkeypatch
):
    root = tmp_path / "tools" / "muscle"
    binary = b"verified executable"
    archive = io.BytesIO()
    with tarfile.open(fileobj=archive, mode="w:bz2") as package:
        member = tarfile.TarInfo("bin/muscle")
        member.size = len(binary)
        package.addfile(member, io.BytesIO(binary))
    payload = archive.getvalue()
    asset = muscle.Asset(
        "https://example.org/muscle.tar.bz2",
        hashlib.sha256(payload).hexdigest(),
        "bin/muscle",
        "bin/muscle",
    )
    responses = iter((b"corrupted", payload))
    monkeypatch.setattr(muscle.sys, "prefix", str(tmp_path))
    monkeypatch.setattr(muscle, "_installation", lambda: (root, (asset,)))
    monkeypatch.setattr(
        muscle, "urlopen", lambda *_args, **_kw: io.BytesIO(next(responses))
    )
    monkeypatch.setattr(muscle.shutil, "which", lambda executable: None)

    def align(command, **_kwargs):
        assert command[1] == "-align"
        assert Path(command[0]).read_bytes() == binary
        Path(command[4]).write_text(">check\nACGT\n", encoding="ascii")
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr(muscle.subprocess, "run", align)
    with pytest.raises(ValueError, match="Checksum verification failed"):
        muscle.install_muscle()
    assert not root.exists()
    assert list(root.parent.iterdir()) == []

    executable = muscle.install_muscle()
    assert executable.read_bytes() == binary
    assert muscle.install_muscle() == executable
    assert muscle.find_muscle(TreeConfig()) == str(executable)
    assert muscle.find_muscle(TreeConfig(muscle_version=3)) is None
    assert muscle.find_muscle(TreeConfig(muscle_executable="custom-muscle")) is None


@pytest.mark.parametrize(
    ("settings", "download"),
    [
        ({}, True),
        ({"enabled": False}, False),
        ({"top_clones": 0}, False),
        ({"alignment": "pairwise"}, False),
        ({"muscle_version": 3}, False),
        ({"muscle_executable": "custom-muscle"}, False),
    ],
)
def test_launcher_installs_tools_only_for_default_muscle(
    tmp_path, monkeypatch, settings, download
):
    source = tmp_path / "input.tsv"
    source.touch()
    args = [
        "--install-tools",
        "run",
        "analysis.toml",
        "--output",
        str(tmp_path / "out"),
    ]
    config = Config(
        input=InputConfig(path=str(source)), tree=replace(TreeConfig(), **settings)
    )
    events = []

    def run(*_args):
        events.append("run")
        return {"clone_count": 0, "clonotype_count": 0}

    monkeypatch.setattr(cli, "load_config", lambda _path: config)
    monkeypatch.setattr(cli, "install_muscle", lambda: events.append("install"))
    monkeypatch.setattr(cli, "run", run)

    assert cli.main(args) == 0
    assert events == (["install", "run"] if download else ["run"])
