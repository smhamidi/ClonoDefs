"""Download and locate the project's platform-specific MUSCLE installation."""

from __future__ import annotations

import hashlib
import io
import logging
import platform
import shutil
import subprocess
import sys
import tarfile
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlopen
from zipfile import BadZipFile, ZipFile

from .config import TreeConfig

LOG = logging.getLogger(__name__)
MUSCLE_VERSION = "5.3"
_RELEASE = f"https://github.com/rcedgar/muscle/releases/download/v{MUSCLE_VERSION}"
_CONDA = "https://conda.anaconda.org"


@dataclass(frozen=True)
class Asset:
    url: str
    sha256: str
    target: str
    member: str = ""


# The Bioconda builds on macOS and ARM Linux find their runtime files in ../lib.
ASSETS = {
    ("Linux", "x86_64"): (
        Asset(
            f"{_RELEASE}/muscle-linux-x86.v5.3",
            "318abeb951d786a3e2532714cc81ad3b3d8f79a2b517dc31316eeb5b694db2bc",
            "bin/muscle",
        ),
    ),
    ("Linux", "arm64"): (
        Asset(
            f"{_CONDA}/bioconda/linux-aarch64/muscle-5.3-h163da20_3.tar.bz2",
            "05e5f3d5652784e33fa19ecde0a7cc0ddb5c330717a08a31c18e5727ff9125c8",
            "bin/muscle",
            "bin/muscle",
        ),
        Asset(
            f"{_CONDA}/conda-forge/linux-aarch64/libgcc-14.3.0-h8acb6b2_20.conda",
            "2290ab4234ebdf84608733a98bea1fbfb7211f1f5f7a2429405d40fd6b03c2e8",
            "lib/libgcc_s.so.1",
            "lib/libgcc_s.so.1",
        ),
        Asset(
            f"{_CONDA}/conda-forge/linux-aarch64/libgomp-14.3.0-h8acb6b2_20.conda",
            "b889cf3e391261601a5cdc24b8640a908bbc665039e64bffa47f99cb3af2961d",
            "lib/libgomp.so.1",
            "lib/libgomp.so.1.0.0",
        ),
        Asset(
            f"{_CONDA}/conda-forge/linux-aarch64/libstdcxx-14.3.0-hef695bb_20.conda",
            "54a7da766b1e8a7636358cd0ea7a7b0525a1a7ddb0ac9e6ce6f7fa361cf43fd1",
            "lib/libstdc++.so.6",
            "lib/libstdc++.so.6.0.33",
        ),
    ),
    ("Darwin", "arm64"): (
        Asset(
            f"{_CONDA}/bioconda/osx-arm64/muscle-5.3-h28ef24b_3.tar.bz2",
            "7a757e427124b75663dcca5dadbb8061013c498f1da5ecda542e6528abd372fc",
            "bin/muscle",
            "bin/muscle",
        ),
        Asset(
            f"{_CONDA}/conda-forge/osx-arm64/llvm-openmp-18.1.8-h31f6cbb_2.conda",
            "992603401c59a2aab5528da36f281105fb71fe883124377b860ef05b86471201",
            "lib/libomp.dylib",
            "lib/libomp.dylib",
        ),
        Asset(
            f"{_CONDA}/conda-forge/osx-arm64/libcxx-21.1.8-h55c6f16_4.conda",
            "58652cf28e5e182ef2d69f18f288669539918990ba1174f53f703a98d5f3d823",
            "lib/libc++.1.dylib",
            "lib/libc++.1.0.dylib",
        ),
    ),
    ("Darwin", "x86_64"): (
        Asset(
            f"{_CONDA}/bioconda/osx-64/muscle-5.3-h8e8ab34_3.tar.bz2",
            "221bf1c809c03a5d790caf773d7f0e8de53701c38ce6e1280a5012c36c295c99",
            "bin/muscle",
            "bin/muscle",
        ),
        Asset(
            f"{_CONDA}/conda-forge/osx-64/llvm-openmp-18.1.8-ha35c2f8_2.conda",
            "d8e09672eaf99716fd027aabbc510853b557af74b1d1a58c24a5f735bea43964",
            "lib/libomp.dylib",
            "lib/libomp.dylib",
        ),
        Asset(
            f"{_CONDA}/conda-forge/osx-64/libcxx-21.1.8-hc69e625_4.conda",
            "8954efe6a7d872eb10d1e8e31566c942b61a7a3b7a1a91017764a71aef892448",
            "lib/libc++.1.dylib",
            "lib/libc++.1.0.dylib",
        ),
    ),
    ("Windows", "x86_64"): (
        Asset(
            f"{_RELEASE}/muscle-win64.v5.3.exe",
            "a86637db99deb3efa1cb6762c4e3160ca33644608270eb167e4214f1f9409711",
            "bin/muscle.exe",
        ),
        Asset(
            "https://download.microsoft.com/download/4/7/c/"
            "47c6134b-d61f-4024-83bd-b9c9ea951c25/Microsoft.VCLibs.x64.14.00.Desktop.appx",
            "b56a9101f706f9d95f815f5b7fa6efbac972e86573d378b96a07cff5540c5961",
            "bin/vcomp140.dll",
            "vcomp140.dll",
        ),
    ),
}


def _installation() -> tuple[Path, tuple[Asset, ...]]:
    system = platform.system()
    machine = platform.machine().lower()
    arch = {"amd64": "x86_64", "aarch64": "arm64"}.get(machine, machine)
    assets = ASSETS.get((system, arch), ())
    # Changes to any pinned artifact get a distinct installation directory.
    asset_key = hashlib.sha256("".join(asset.sha256 for asset in assets).encode())
    folder = (
        f"muscle-{MUSCLE_VERSION}-{system.lower()}-{arch}-{asset_key.hexdigest()[:12]}"
    )
    return Path(sys.prefix) / "clonodefs-tools" / folder, assets


def uses_default_muscle(settings: TreeConfig) -> bool:
    return settings.muscle_version == 5 and settings.muscle_executable == "muscle"


def find_muscle(settings: TreeConfig) -> str | None:
    if uses_default_muscle(settings) and sys.prefix != sys.base_prefix:
        directory, assets = _installation()
        if assets and all((directory / asset.target).is_file() for asset in assets):
            return str(directory / assets[0].target)
    return shutil.which(settings.muscle_executable)


def _fetch(asset: Asset) -> bytes:
    with urlopen(asset.url, timeout=45) as response:
        data = response.read()
    if hashlib.sha256(data).hexdigest() != asset.sha256:
        raise ValueError(
            f"Checksum verification failed for {asset.url.rsplit('/', 1)[-1]}"
        )
    if not asset.member:
        return data
    if asset.url.endswith(".appx"):
        with ZipFile(io.BytesIO(data)) as package:
            return package.read(asset.member)
    if asset.url.endswith(".conda"):
        name = asset.url.rsplit("/", 1)[-1].removesuffix(".conda")
        with ZipFile(io.BytesIO(data)) as package:
            data = package.read(f"pkg-{name}.tar.zst")
    with tarfile.open(fileobj=io.BytesIO(data)) as package:
        member = package.getmember(asset.member)
        if not member.isfile():
            raise ValueError(f"Expected a file named {asset.member} in the download")
        with package.extractfile(member) as source:
            return source.read()


def _check_alignment(executable: Path, directory: Path) -> None:
    source = directory / "check.fasta"
    aligned = directory / "aligned.fasta"
    source.write_text(
        ">a\nAAAACCGGTTAAAA\n>b\nAAACTGGTTAAAA\n>c\nAAAACCTGTTAAAA\n",
        encoding="ascii",
    )
    result = subprocess.run(
        [
            str(executable),
            "-align",
            str(source),
            "-output",
            str(aligned),
            "-threads",
            "1",
        ],
        capture_output=True,
        encoding="utf-8",
        errors="replace",
        timeout=30,
        check=False,
    )
    if result.returncode or not aligned.is_file() or not aligned.stat().st_size:
        detail = (result.stderr or result.stdout).strip().splitlines()
        message = (
            f"MUSCLE could not align the setup example (exit {result.returncode})."
        )
        if detail:
            message += f" {detail[-1][:300]}"
        raise ValueError(message)


def install_muscle() -> Path:
    """Install the pinned tools in the active virtual environment."""
    if sys.prefix == sys.base_prefix:
        raise ValueError("Start setup with the project launcher shown in the README")
    directory, assets = _installation()
    if not assets:
        raise ValueError(
            "Automatic MUSCLE setup is unavailable for this operating system and processor"
        )
    executable = directory / assets[0].target
    if all((directory / asset.target).is_file() for asset in assets):
        return executable
    if sys.version_info < (3, 14) and any(
        asset.url.endswith(".conda") for asset in assets
    ):
        raise ValueError(
            "Use the project launcher to install MUSCLE with its local Python 3.14"
        )

    LOG.info("Downloading MUSCLE %s and its local runtime files", MUSCLE_VERSION)
    directory.parent.mkdir(parents=True, exist_ok=True)
    try:
        with TemporaryDirectory(prefix=".muscle-", dir=directory.parent) as tmp:
            staged = Path(tmp) / "package"
            for asset in assets:
                path = staged / asset.target
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(_fetch(asset))
            candidate = staged / assets[0].target
            candidate.chmod(0o755)
            _check_alignment(candidate, Path(tmp))
            try:
                staged.rename(directory)
            except OSError:
                if not all((directory / asset.target).is_file() for asset in assets):
                    raise
    except (
        OSError,
        ValueError,
        KeyError,
        tarfile.TarError,
        BadZipFile,
        subprocess.TimeoutExpired,
    ) as error:
        raise ValueError(f"MUSCLE setup could not finish. {error}") from error
    LOG.info("MUSCLE %s is ready", MUSCLE_VERSION)
    return executable
