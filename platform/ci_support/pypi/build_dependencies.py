#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = ["cmake>=4.4,<4.5", "httpx2"]
# ///
"""Build the native dependencies for macOS and Windows Cantera wheels.

Install uv and a native compiler toolchain. On macOS, also install Ninja.
Windows builds use the Visual Studio 18 2026 generator. From the repository
root, run the following command in a shell.

    uv run platform/ci_support/pypi/build_dependencies.py build

uv runs the script with Python 3.12 or newer and installs CMake 4.4 in an
isolated environment. Before building wheels, set the printed environment
variables in your shell. In GitHub Actions, the script writes them to GITHUB_ENV.

When updating a dependency in the adjacent dependencies.toml file, update
version and sha256 together. The sha256 value must match the SHA-256 digest
of the file downloaded from the specified URL.

The script reuses installations under <project_path>/cache/<name>/<version>
when their completion markers match the current build fingerprint. The
fingerprint covers this script, dependencies.toml, the platform and architecture,
the CMake version and generator, and the build settings. Rebuilding HDF5 also
invalidates HighFive's completion marker.

The script downloads source files concurrently and verifies all SHA-256 digests
before building the libraries in dependency order. It removes each dependency's
temporary directory after a successful installation. If a download or build
fails, it preserves the directory and prints its path. In GitHub Actions, check
the Build native dependencies step log for CMake and compiler output.
"""

import argparse
import asyncio
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import tomllib
import zipfile
from dataclasses import dataclass
from pathlib import Path, PureWindowsPath

import httpx2

SCRIPT = Path(__file__).resolve()
CONFIG = SCRIPT.with_name("dependencies.toml")
SOURCE_NAMES = (
    "hdf5",
    "libaec",
    "zlib",
    "highfive",
    "sundials",
    "yaml-cpp",
    "fmt",
    "eigen",
)
MARKER = ".build-complete.json"


@dataclass(frozen=True)
class Source:
    version: str
    sha256: str
    url: str

    @property
    def filename(self) -> str:
        return self.url.rsplit("/", 1)[-1]


def load_sources(path: Path = CONFIG) -> dict[str, Source]:
    config = tomllib.loads(path.read_text(encoding="utf-8"))
    sources = {}
    for name in SOURCE_NAMES:
        entry = config.get(name)
        if not isinstance(entry, dict):
            raise ValueError(f"{path}: missing [{name}] table")
        version = entry.get("version")
        if not isinstance(version, str) or not re.fullmatch(
            r"[0-9]+(?:\.[0-9]+)+", version
        ):
            raise ValueError(f"{path}: invalid {name}.version")
        sha256 = entry.get("sha256")
        if not isinstance(sha256, str) or not re.fullmatch(r"[a-f0-9]{64}", sha256):
            raise ValueError(f"{path}: invalid {name}.sha256")
        url = entry.get("url")
        if not isinstance(url, str) or not url.startswith("https://"):
            raise ValueError(f"{path}: invalid {name}.url")
        sources[name] = Source(version, sha256, url.replace("{version}", version))
    return sources


@dataclass(frozen=True)
class Dependency:
    name: str
    source: Source
    prefix: Path
    options: tuple[str, ...]
    extra_sources: tuple[Source, ...] = ()


def hdf5_dependency(sources: dict[str, Source], prefix: Path) -> Dependency:
    libaec = sources["libaec"]
    zlib = sources["zlib"]
    return Dependency(
        name="hdf5",
        source=sources["hdf5"],
        extra_sources=(zlib, libaec),
        prefix=prefix,
        options=(
            "-DHDF5_ENABLE_Z_LIB_SUPPORT:BOOL=ON",
            "-DHDF5_ENABLE_SZIP_SUPPORT:BOOL=ON",
            "-DHDF5_BUILD_EXAMPLES:BOOL=OFF",
            "-DHDF5_BUILD_TOOLS:BOOL=OFF",
            "-DBUILD_TESTING:BOOL=OFF",
            "-DHDF5_ALLOW_EXTERNAL_SUPPORT:STRING=TGZ",
            "-DZLIB_PACKAGE_NAME:STRING=zlib",
            f"-DZLIB_TGZ_NAME:STRING={zlib.filename}",
            "-DZLIB_USE_LOCALCONTENT:BOOL=ON",
            "-DLIBAEC_PACKAGE_NAME:STRING=libaec",
            f"-DLIBAEC_TGZ_NAME:STRING={libaec.filename}",
            "-DLIBAEC_USE_LOCALCONTENT:BOOL=ON",
            "-DHDF_PACKAGE_NAMESPACE:STRING=ct_",
        ),
    )


def highfive_dependency(highfive: Source, prefix: Path, hdf5_prefix: Path) -> Dependency:
    return Dependency(
        name="highfive",
        source=highfive,
        prefix=prefix,
        options=(
            "-DCMAKE_POLICY_VERSION_MINIMUM=3.5",
            f"-DHDF5_ROOT={hdf5_prefix.as_posix()}",
            "-DHIGHFIVE_USE_BOOST:BOOL=OFF",
            "-DHIGHFIVE_UNIT_TESTS:BOOL=OFF",
            "-DHIGHFIVE_EXAMPLES:BOOL=OFF",
            "-DHIGHFIVE_BUILD_DOCS:BOOL=OFF",
        ),
    )


def sundials_dependency(sundials: Source, prefix: Path, system: str) -> Dependency:
    options = (
        "-DEXAMPLES_INSTALL=OFF",
        "-DEXAMPLES_ENABLE_C=OFF",
        "-DBUILD_ARKODE=OFF",
        "-DBUILD_CVODE=OFF",
        "-DBUILD_IDA=OFF",
        "-DBUILD_KINSOL=OFF",
        "-DBUILD_CPODES=OFF",
        "-DBUILD_FORTRAN_MODULE_INTERFACE=OFF",
    )
    if system == "Darwin":
        options += (
            "-DENABLE_LAPACK=ON",
            "-DBLA_VENDOR=Apple",
            "-DSUNDIALS_LAPACK_CASE=LOWER",
            "-DSUNDIALS_LAPACK_UNDERSCORES=NONE",
        )
    return Dependency(
        name="sundials",
        source=sundials,
        prefix=prefix,
        options=options,
    )


def yaml_cpp_dependency(yaml: Source, prefix: Path) -> Dependency:
    return Dependency(
        name="yaml-cpp",
        source=yaml,
        prefix=prefix,
        options=(
            "-DCMAKE_POLICY_VERSION_MINIMUM=3.5",
            "-DCMAKE_INSTALL_LIBDIR:STRING=lib",
            "-DYAML_CPP_FORMAT_SOURCE:BOOL=OFF",
            "-DBUILD_TESTING:BOOL=OFF",
            "-DBUILD_SHARED_LIBS:BOOL=ON",
        ),
    )


def fmt_dependency(fmt: Source, prefix: Path) -> Dependency:
    return Dependency(
        name="fmt",
        source=fmt,
        prefix=prefix,
        options=(
            "-DCMAKE_INSTALL_LIBDIR=lib",
            "-DFMT_DOC:BOOL=OFF",
            "-DFMT_TEST:BOOL=OFF",
            "-DBUILD_SHARED_LIBS:BOOL=ON",
        ),
    )


def eigen_dependency(eigen: Source, prefix: Path) -> Dependency:
    return Dependency(
        name="eigen",
        source=eigen,
        prefix=prefix,
        options=(
            "-DEIGEN_BUILD_DOC:BOOL=OFF",
            "-DEIGEN_BUILD_DEMOS:BOOL=OFF",
            "-DEIGEN_BUILD_CMAKE_PACKAGE:BOOL=ON",
            "-DBUILD_TESTING:BOOL=OFF",
        ),
    )


def dependency_specs(
    project: Path, sources: dict[str, Source], system: str
) -> list[Dependency]:
    prefixes = {
        name: project / "cache" / name / source.version
        for name, source in sources.items()
    }
    return [
        hdf5_dependency(sources, prefixes["hdf5"]),
        highfive_dependency(
            sources["highfive"], prefixes["highfive"], prefixes["hdf5"]
        ),
        sundials_dependency(sources["sundials"], prefixes["sundials"], system),
        yaml_cpp_dependency(sources["yaml-cpp"], prefixes["yaml-cpp"]),
        fmt_dependency(sources["fmt"], prefixes["fmt"]),
        eigen_dependency(sources["eigen"], prefixes["eigen"]),
    ]


def extract_source(archive: Path, staging: Path) -> Path:
    """Extract without stripping names, then select the unique top-level CMake project."""
    staging.mkdir()
    if zipfile.is_zipfile(archive):
        with zipfile.ZipFile(archive) as source:
            # Check all entries before writing, including Windows drive/UNC paths.
            for member in source.infolist():
                name = member.filename
                target = staging / name
                if (
                    PureWindowsPath(name).drive
                    or "\\" in name
                    or not target.resolve().is_relative_to(staging.resolve())
                    or (member.external_attr >> 16) & 0o170000 == 0o120000
                ):
                    raise ValueError(f"Unsafe ZIP entry in {archive}: {name}")
            source.extractall(staging)
    else:
        with tarfile.open(archive, "r:*") as source:
            source.extractall(staging, filter="data")

    candidates = [
        p for p in staging.rglob("CMakeLists.txt") if p.is_file() and not p.is_symlink()
    ]
    if not candidates:
        raise ValueError(f"{archive}: no CMakeLists.txt found")
    depth = min(len(p.relative_to(staging).parts) for p in candidates)
    roots = sorted(p for p in candidates if len(p.relative_to(staging).parts) == depth)
    if len(roots) != 1:
        raise ValueError(
            f"{archive}: ambiguous source roots: " + ", ".join(str(p) for p in roots)
        )
    root = roots[0].parent
    print(f"Source root for {archive.name}: {root}", flush=True)
    return root


async def download(client: httpx2.AsyncClient, source: Source, work: Path) -> None:
    url = source.url
    destination = work / source.filename
    digest = hashlib.sha256()
    print(f"Downloading {url}", flush=True)
    try:
        async with client.stream("GET", url) as response:
            response.raise_for_status()
            with destination.open("wb") as output:
                async for chunk in response.aiter_bytes():
                    digest.update(chunk)
                    output.write(chunk)
        if digest.hexdigest() != source.sha256:
            raise ValueError(f"SHA-256 mismatch for {source.filename}")
    except BaseException:
        destination.unlink(missing_ok=True)
        print(
            f"Download failed for {url}; working directory retained: {destination.parent}",
            file=sys.stderr,
            flush=True,
        )
        raise


async def download_archives(
    dependencies: list[Dependency], workdirs: dict[str, Path]
) -> None:
    async with httpx2.AsyncClient(follow_redirects=True, timeout=120) as client:
        results = await asyncio.gather(
            *(
                download(client, source, workdirs[dependency.name])
                for dependency in dependencies
                for source in (dependency.source, *dependency.extra_sources)
            ),
            return_exceptions=True,
        )
    # Let every transfer close before raising, and never build after a failed download.
    for result in results:
        if isinstance(result, BaseException):
            raise result


def run_command(command: list[str], env: dict[str, str]) -> None:
    print(f"Running: {subprocess.list2cmdline(command)}", flush=True)
    subprocess.run(command, env=env, check=True)


def is_complete(dependency: Dependency, fingerprint: str) -> bool:
    try:
        return json.loads((dependency.prefix / MARKER).read_text(encoding="utf-8")) == {
            "fingerprint": fingerprint
        }
    except (OSError, ValueError):
        return False


def build_dependency(
    dependency: Dependency,
    fingerprint: str,
    cmake: str,
    generator: str,
    env: dict[str, str],
    work: Path,
) -> None:
    try:
        if dependency.prefix.exists():
            shutil.rmtree(dependency.prefix)
        dependency.prefix.mkdir(parents=True)
        archive = work / dependency.source.filename
        source = extract_source(archive, work / "source")
        build = source / "build"
        build.mkdir(exist_ok=True)
        options = list(dependency.options)
        if dependency.name == "hdf5":
            # Use the verified zlib and libaec archives instead of fetching them again.
            options.append(f"-DTGZPATH:PATH={work.as_posix()}")
        run_command(
            [
                cmake,
                "-S",
                str(source),
                "-B",
                str(build),
                "-G",
                generator,
                "-DCMAKE_BUILD_TYPE=Release",
                f"-DCMAKE_INSTALL_PREFIX={dependency.prefix.as_posix()}",
                *options,
            ],
            env,
        )
        run_command(
            [
                cmake,
                "--build",
                str(build),
                "--target",
                "install",
                "--config",
                "Release",
            ],
            env,
        )
        (dependency.prefix / MARKER).write_text(
            json.dumps({"fingerprint": fingerprint}), encoding="utf-8"
        )
    except BaseException:
        print(
            f"Build failed for {dependency.name}; working directory retained: {work}",
            file=sys.stderr,
            flush=True,
        )
        raise
    else:
        shutil.rmtree(work)


def build_all(
    dependencies: list[Dependency],
    fingerprint: str,
    cmake: str,
    generator: str,
    env: dict[str, str],
) -> None:
    hdf5_rebuild = any(
        dependency.name == "hdf5" and not is_complete(dependency, fingerprint)
        for dependency in dependencies
    )
    if hdf5_rebuild:
        for dependency in dependencies:
            if dependency.name == "highfive":
                (dependency.prefix / MARKER).unlink(missing_ok=True)

    pending = []
    for dependency in dependencies:
        if is_complete(dependency, fingerprint):
            print(f"Using cached {dependency.name}: {dependency.prefix}", flush=True)
        else:
            pending.append(dependency)
    if not pending:
        return

    workdirs = {
        dependency.name: Path(
            tempfile.mkdtemp(
                prefix=f"{dependency.name}-",
                dir=env.get("RUNNER_TEMP") or None,
            )
        )
        for dependency in pending
    }
    asyncio.run(download_archives(pending, workdirs))
    for dependency in pending:
        build_dependency(
            dependency, fingerprint, cmake, generator, env, workdirs[dependency.name]
        )


def environment_settings(dependencies: list[Dependency], system: str) -> dict[str, str]:
    paths = {
        dependency.name: dependency.prefix.as_posix() for dependency in dependencies
    }
    settings = {
        name: paths[key]
        for name, key in (
            ("HDF5_ROOT", "hdf5"),
            ("HighFive_ROOT", "highfive"),
            ("SUNDIALS_ROOT", "sundials"),
            ("YAML_CPP_ROOT", "yaml-cpp"),
            ("Eigen3_ROOT", "eigen"),
            ("FMT_ROOT", "fmt"),
        )
    }
    if system == "Darwin":
        library_path = ":".join(
            f"{paths[name]}/lib" for name in ("hdf5", "sundials", "yaml-cpp", "fmt")
        )
        # Keep native dependencies compatible with the SCons minimum documented
        # in doc/sphinx/develop/compiling/compilation-reqs.md.
        settings.update(
            MACOSX_DEPLOYMENT_TARGET="11.0", REPAIR_LIBRARY_PATH=library_path
        )
    else:
        settings.update(
            {
                f"{key}_LIB_DIR": f"{paths[name]}/bin"
                for key, name in (
                    ("HDF5", "hdf5"),
                    ("SUNDIALS", "sundials"),
                    ("YAML_CPP", "yaml-cpp"),
                    ("FMT", "fmt"),
                )
            }
        )
    return settings


def export_environment(settings: dict[str, str]) -> None:
    text = "".join(f"{name}={value}\n" for name, value in settings.items())
    print(text, end="", flush=True)
    if destination := os.environ.get("GITHUB_ENV"):
        with open(destination, "a", encoding="utf-8", newline="\n") as output:
            output.write(text)


def build_fingerprint(
    config: Path,
    system: str,
    architecture: str,
    cmake_version: str,
    generator: str,
    settings: dict[str, str],
) -> str:
    digest = hashlib.sha256(SCRIPT.read_bytes() + b"\0" + config.read_bytes())
    digest.update(
        json.dumps(
            [system, architecture, cmake_version, generator, settings], sort_keys=True
        ).encode()
    )
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "project_path",
        type=Path,
        help="Project directory containing the dependency cache",
    )
    args = parser.parse_args()
    system = platform.system()
    if system not in {"Darwin", "Windows"}:
        parser.error(f"Unsupported build platform: {system}; expected macOS or Windows")
    project = args.project_path.resolve()
    if any(c in str(project) for c in "\r\n"):
        parser.error("Project path must not contain newlines")
    sources = load_sources()
    # Resolve the native binary from the uv-managed package, never a system CMake.
    from cmake import CMAKE_BIN_DIR

    cmake = str(Path(CMAKE_BIN_DIR) / ("cmake.exe" if system == "Windows" else "cmake"))
    cmake_version = subprocess.run(
        [cmake, "--version"], check=True, capture_output=True, text=True
    ).stdout.strip()
    print(cmake_version, flush=True)
    generator = "Ninja" if system == "Darwin" else "Visual Studio 18 2026"
    dependencies = dependency_specs(project, sources, system)
    settings = environment_settings(dependencies, system)
    env = os.environ.copy()
    if system == "Darwin":
        env["MACOSX_DEPLOYMENT_TARGET"] = settings["MACOSX_DEPLOYMENT_TARGET"]
    fingerprint = build_fingerprint(
        CONFIG, system, platform.machine(), cmake_version, generator, settings
    )
    build_all(dependencies, fingerprint, cmake, generator, env)
    export_environment(settings)


if __name__ == "__main__":
    try:
        main()
    except (
        OSError,
        httpx2.HTTPError,
        TypeError,
        ValueError,
        subprocess.CalledProcessError,
        tarfile.TarError,
        zipfile.BadZipFile,
    ) as error:
        sys.exit(f"Dependency build failed: {error}")
