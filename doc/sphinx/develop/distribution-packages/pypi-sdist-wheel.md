# Distributing sdist and Wheel Packages via PyPI

Cantera has been [distributed on PyPI](https://pypi.org/project/Cantera/) as a source
distribution (sdist) and a wheel since v2.6.0 in 2022. Wheels are Python's binary
distribution format, where source code is compiled to platform-specific libraries to
eliminate the need for user machines to have compilers and dependencies installed.
Source distributions are also uploaded so that platforms where a wheel is not available
can still attempt to build Cantera from the source code.

This page describes how to build sdists and wheels for Cantera, and how these are built
for distribution via PyPI. Some of the trade-offs in selecting the current build system
are documented in the relevant [enhancement
issue](https://github.com/Cantera/enhancements/issues/205). The
[packaging workflow](https://github.com/Cantera/cantera/blob/main/.github/workflows/packaging.yml)
builds and tests these distributions in the Cantera repository.

The build has two steps.

1. SCons builds an sdist from the Git checkout with `scons sdist`.
2. `cibuildwheel` builds and tests wheels from that sdist.

Building from the sdist tests whether the published archive contains everything
needed to build a wheel. It also lets `cibuildwheel` install build dependencies
using the configuration in the archive.

## TLDR

This set of steps should build an sdist and wheel on a developer's machine for local
testing.

1. Clone the repository and run `git submodule update --init data/example_data`
   to include the example mechanisms.
1. Run `pixi run -e wheel sdist` from the repository root. This provides SCons
   and [uv](https://docs.astral.sh/uv/) and runs `scons sdist`.
1. Building the wheel requires that Boost and libhdf5 are available on the build system.
   If these are not installed in standard locations, you can set the `Boost_ROOT` and
   `HDF5_ROOT` environment variables to point to the correct location. On Linux, you
   will also need to install OpenBLAS (macOS uses Apple's Accelerate framework to
   provide LAPACK).
1. Build a wheel from the archive. Replace the example filename below with the
   one printed by SCons.

   ```sh
   pixi run -e wheel uv build --wheel build/python_sdist/dist/cantera-4.0.0a2.tar.gz --out-dir build/wheelhouse
   ```

Look for the wheel in `build/wheelhouse`. You can inspect the archive with
`unzip -l <path to the wheel>` or install it in a fresh virtual environment with
`python -m pip install <path to the wheel>`.

## Source Distributions

SCons and `uv` build the sdist from the Git checkout, including the contents of
the `data/example_data` submodule. Compiled dependencies such as NumPy and Boost
are needed only when building a wheel.

To build the sdist, run `scons sdist` from the repository root.

```{note}
For versions 2.6 and 3.0, all the usual dependencies to build Cantera from source
are required. Starting with 3.1, the build process for the sdist was simplified to
pull in external dependencies at wheel-build time, rather than copying code from the
Cantera external source tree into the sdist.
```

The code for the sdist is located in the `interfaces/python_sdist` folder. Building the
sdist takes two steps:

1. SCons runs the `build_sdist.py` file to copy all the relevant source files into the
   `build/python_sdist` folder.
2. SCons runs `uv build --sdist` to create a source archive using
   `scikit-build-core` as the build backend.

Both of these steps are done at "configure" time in SCons, when SCons is first parsing
the SConstruct and SConscript files. If the build is successful, SCons will exit before
performing any configuration or platform checks. This is why the build is done at
configure time, to avoid these time-consuming checks that aren't necessary since the
sdist just copies files into the `build` folder.

If successful, the `.tar.gz` file will be located in the `build/python_sdist/dist`
folder.

### Sdist configuration

The configuration for the sdist is done in the `pyproject.toml.in` file. This is a
template file that is filled in at build time by the `build_sdist.py` script. It needs
to be filled in by SCons because that's where we define the version of Cantera, in the
`SConstruct` file.

You can read more about the standard fields in the `pyproject.toml` file in the [PyPA
documentation](https://packaging.python.org/en/latest/specifications/pyproject-toml/).
You can read more about the `scikit-build` fields in the [`scikit-build-core`
documentation](https://scikit-build-core.readthedocs.io/en/latest/).

## Wheels

As mentioned above, wheels (`.whl` files) are Python's standard binary distribution
artifact. Similar to Conda packages, wheels include compiled libraries specific to a
particular platform, so that end users don't need to have compilers installed to use a
package.

Run `uv build --wheel` in the unpacked sdist directory to build a wheel locally.
The build frontend installs `scikit-build-core` to manage building the wheel from
Cantera's C++ and Cython source files.

`scikit-build-core` uses CMake to manage the compiling and linking process for the
wheel. Most of the configuration for the wheel build is therefore done in the
`CMakeLists.txt` files in the `interfaces/python_sdist` folder. These are copied into
the `build/python_sdist` folder and from there into the actual sdist tarball.

```{note}
The minimum required version of CMake is 3.27 to support all the options we use with
[`FetchContent`](https://cmake.org/cmake/help/latest/module/FetchContent.html). A
compatible version should be installed by `scikit-build-core` if it isn't available
on the system. Linux and macOS hosts also require the Ninja build system, version 1.13
or greater. This should also be installed by `scikit-build-core` at build time if isn't
available on the system.
```

There are essentially 4 stages to the wheel build:

1. External dependencies (`eigen`, `fmt`, `SUNDIALS`, `HighFive`, `yaml-cpp`) are either
   located on the system, or downloaded and compiled using the `FetchContent` mechanism
1. Cantera's C++ source code is built and linked to the appropriate dependencies
1. Cython runs and generates C++ source code for the Python interface
1. The generated C++ is compiled, linked to `libcantera`, and packaged into the `.whl`
   file

```{note}
Cantera's other dependencies, specifically Boost and libhdf5, are neither installed nor
built during the wheel build and must be pre-installed on the build system. I couldn't
find a way to have eigen and HighFive, respectively, find those dependencies if they
were also installed using `FetchContent`. If Boost and libhdf5 are installed in
non-standard directories, you can use the `Boost_ROOT` or `Boost_INCLUDE_DIRS` and
`HDF5_ROOT` variables to specify the correct locations. See the CMake documentation for
[`find_package()`](https://cmake.org/cmake/help/latest/command/find_package.html).
```

Steps 1 and 2 above are set up in the `interfaces/python_sdist/src/CMakeLists.txt` file.
Steps 3 and 4 are set up in the `interfaces/python_sdist/cantera/CMakeLists.txt` file.

## Building wheels in GitHub Actions

The [Build Python packages workflow](https://github.com/Cantera/cantera/actions/workflows/packaging.yml)
runs on pushes to `main` and `v*` tags. It also runs on pull requests to `main` that
change the workflow or files under `interfaces/python_sdist/` or
`platform/ci_support/pypi/`. This includes the sdist template at
`interfaces/python_sdist/pyproject.toml.in`.

The workflow builds one sdist and uploads it as
`cibw-sdist`. Each wheel job downloads that archive and runs `cibuildwheel` with the
configuration from `interfaces/python_sdist/pyproject.toml.in`. The job runs the Python
tests from the same commit against each installed wheel. Download the
`cibw-wheels-*` artifacts from the workflow run to inspect or test them locally.
The `wasm32` matrix target builds the [Pyodide wheels](pyodide-wheel).

Linux builds for x86-64 and ARM64 use Cantera's
[custom manylinux images](https://github.com/Cantera/cantera-base-manylinux),
which include the native dependencies. The macOS ARM64 and Windows x64 jobs install
Boost separately and build the remaining dependencies using
`platform/ci_support/pypi/build_dependencies.py`.

### Building macOS and Windows dependencies locally

Install [uv](https://docs.astral.sh/uv/getting-started/installation/) and the native
compiler toolchain. On macOS, install Ninja as well. Windows builds use the Visual
Studio 18 2026 generator. Run the following command from the repository root.

```sh
uv run platform/ci_support/pypi/build_dependencies.py build
```

The script uses Python 3.12 or newer and installs CMake 4.4 in its own environment.
Each entry in `platform/ci_support/pypi/dependencies.toml` specifies a version,
a download URL and a SHA-256 digest. Update the digest whenever the archive changes.
The script downloads archives concurrently, verifies their hashes and installs the
libraries in dependency order under `build/cache/<name>/<version>`. It prints the
environment variables to set in your shell before building wheels. In Actions
it writes them to `GITHUB_ENV`.

The script reuses completed installations while the script, configuration, platform,
CMake version and build settings match. Rebuilding HDF5 also rebuilds HighFive.
CMake and compiler output appears in the **Build native dependencies** step log.
On failure the script prints the working directory and leaves it in place for
local debugging. On GitHub-hosted runners that directory disappears when the job
ends. Successful builds remove their temporary directories.

## Publishing the sdist and wheels

Pushing a `v*` release tag to `Cantera/cantera` starts a PyPI release. Manual runs
default to `none`, which builds and tests the packages and saves them as workflow
artifacts without publishing to either index, even when you select a release tag.
Choose `testpypi` to test an upload or `pypi` to publish an existing `v*` release tag.
Pull requests and pushes to `main` only build artifacts.

To publish an existing release with the GitHub CLI, replace `vX.Y.Z` with its tag.

```sh
gh workflow run packaging.yml --repo Cantera/cantera --ref vX.Y.Z -f upload=pypi
```

Tag builds and manual runs bypass caches to prevent a compromised cache entry
from altering the release artifacts through [cache poisoning](https://docs.zizmor.sh/audits/#cache-poisoning).
All five wheel targets must pass before the workflow uploads the sdist, native wheels
and Pyodide wheels to the selected index. Download and test those artifacts before
approving the `pypi` deployment. To retry a failed build, open the original workflow
run and re-run the failed jobs.

## Tips

* With CMake 3.27 or later, `*_ROOT` locations for dependencies can be spelled as either
  the canonical spelling defined by the library (for example, `Boost_ROOT`) or as all
  upper-case (for example, `BOOST_ROOT`). This behavior is configured by [CMake Policy
  0144](https://cmake.org/cmake/help/latest/policy/CMP0144.html).
