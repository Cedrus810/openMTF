# Build and test

[中文](build.zh-CN.md)

## Requirements

- CMake 3.24 or newer.
- A C++20 compiler with OpenMP support. The reference build uses GCC 14.
- BLAS/LAPACK with the LAPACKE C interface: OpenBLAS (which contains LAPACKE), or reference LAPACK plus `liblapacke`; `liblapacke` is linked when it is found.
- Optional, for the Python module: Python 3 with its development headers (`Python.h`). The interpreter is the one found by pybind11.
- Optional, for plots and 3D views ([viz.md](viz.md)): Matplotlib (2D) and VTK (3D) in the same Python. They are not needed to build.

Third-party libraries are not installed by hand. CMake downloads pinned tarballs and checks their SHA256:

| Library | Version | Used for |
|---|---|---|
| [Eigen](https://eigen.tuxfamily.org) | 3.4.0 | dense matrices and solvers |
| [libcint](https://github.com/sunqm/libcint) | 6.1.2 | one-electron integrals |
| [libxc](https://libxc.gitlab.io) | 7.0.0 | exchange-correlation functionals ([functionals.md](functionals.md)) |
| [pybind11](https://github.com/pybind/pybind11) | 3.0.1 | Python module |
| [Catch2](https://github.com/catchorg/Catch2) | 3.7.1 | unit tests |

## Configure and build

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 16
```

`Release` is the default when `CMAKE_BUILD_TYPE` is not given.

| Build option | Default | Meaning |
|---|---|---|
| `OPENMTF_BUILD_TESTS` | `ON` | Build the Catch2 unit tests |
| `OPENMTF_BUILD_PYTHON` | `ON` | Build the pybind11 module `openmtf._core` |
| `OPENMTF_DEPS_DIR` | empty | Directory with pre-downloaded dependency tarballs |

To select a specific interpreter for the bindings, pass `-DPython_EXECUTABLE=/path/to/python3`.

The build tree contains:

| Path | Content |
|---|---|
| `build/apps/openmtf/openmtf` | command-line tool |
| `build/python/openmtf/` | Python package (`__init__.py`, the compiled `_core` module, and `viz/`) |
| `build/tests/openmtf_tests` | unit-test executable |

### Install

Install the CLI and license files with CMake:

```sh
cmake --install build --component openmtf --prefix /path/to/prefix
```

The command is installed as `<prefix>/bin/openmtf`. To install only the Python
module into a site-packages directory:

```sh
cmake --install build --component python --prefix /path/to/site-packages
```

A Python wheel can be built with `python3 -m pip wheel . --wheel-dir dist`.
Plotting dependencies remain optional: install `openmtf[viz]` for Matplotlib and
VTK support.

## Offline build

Download the five tarballs listed in `cmake/deps.cmake` (file names `eigen-3.4.0.tar.gz`, `v6.1.2.tar.gz`, `libxc-7.0.0.tar.gz`, `v3.0.1.tar.gz`, `v3.7.1.tar.gz`) into one directory and set `-DOPENMTF_DEPS_DIR=<directory>`. The hash check is the same as for a download.

## Tests

```sh
ctest --test-dir build --output-on-failure
```

The tests use Catch2. `tests/test_python_api.py` is run separately with the build tree on the path:

```sh
PYTHONPATH=build/python python3 tests/test_python_api.py
```

### Tests that need the Multiwfn examples

Several tests read wavefunction files from the example set shipped with Multiwfn. The path is fixed relative to the source tree:

```
Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples/
```

That directory is not part of this repository. From a clean clone, the tests that open those files are expected to fail with a parse error; only the one test that checks for the directory explicitly (`test_integrals.cpp`) reports itself as skipped. To run the full suite, unpack the official Multiwfn package for version 2026.11.29 at the repository root, so that the path above exists.

## Tips

- On a slow network disk, put the build tree on a local disk: `-B /path/on/local/disk`.
- The first configure step needs network access unless `OPENMTF_DEPS_DIR` is set.
