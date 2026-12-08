[![Unit tests: Ubuntu](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/unit-ubuntu.yml/badge.svg)](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/unit-ubuntu.yml)
[![Unit tests: macOS](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/unit-macos.yml/badge.svg)](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/unit-macos.yml)
[![Regression test](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/regression.yml/badge.svg)](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/regression.yml)
[![Python wheels](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/python-wheels.yml/badge.svg)](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/python-wheels.yml)

[![Static analysis checks](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/static-analysis.yml/badge.svg)](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/static-analysis.yml)
[![Sanitiser checks](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/sanitisers.yml/badge.svg)](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/sanitisers.yml)
[![codecov](https://codecov.io/gh/PalamaraLab/PrepareDecoding/branch/main/graph/badge.svg)](https://codecov.io/gh/PalamaraLab/PrepareDecoding)

# Prepare Decoding

Prepare Decoding computes the decoding quantities that [ASMC and FastSMC](https://github.com/PalamaraLab/ASMC) use
to infer pairwise coalescence times, from a demographic model, a time discretization and allele frequencies.

## Quickstart

### Install the Python package from PyPI

Most functionality is available through a Python package which can be installed with:

```bash
pip install asmc-preparedecoding
```

This Python package is currently available on Linux (x86_64 and aarch64) and macOS (Apple Silicon).

For example, to compute decoding quantities for the built-in CEU demography and UK Biobank allele frequencies:

```python
from asmc.preparedecoding import prepare_decoding

dq = prepare_decoding(
    demography="CEU",                              # or a .demo file
    discretization=[[30.0, 15], [100.0, 15], 39],  # or a .disc file
    frequencies="UKBB",                            # or a .frq file
    samples=300,
)

# Write CEU_UKBB.decodingQuantities.gz, the file ASMC reads
dq.save_decoding_quantities("CEU_UKBB")
```

This takes a few minutes, mostly to calculate the CSFS.
To reuse the CSFS with the same settings, save it with `dq.save_csfs("CEU_UKBB")` and pass
`csfs_file="CEU_UKBB.csfs"` next time.

See the [API documentation](docs/api.md) for every option, and [file formats](docs/file_formats.md) for the input and
output files.

More examples for using the Python package can be found in the following Jupyter notebook:
- [creating decoding quantities](notebooks/CreatingDecodingQuantities.ipynb)

Please note that you must install Jupyter in order to view the notebook, and then open it:

```bash
pip install jupyter
jupyter-notebook notebooks/CreatingDecodingQuantities.ipynb
```

### Compiling the C++ library and executable

Get the source:

```bash
git clone https://github.com/PalamaraLab/PrepareDecoding.git
cd PrepareDecoding
```

You need a C++17 compiler and CMake 3.25 or later (`pip install cmake` gets a recent one).
GMP, MPFR and zlib should be obtained from your package manager prior to the CMake configuration step.
Other dependencies (Eigen, {fmt}, cereal, cxxopts, and Catch2 for the tests) are fetched automatically by CMake.

- Ubuntu/Debian:
    ```bash
    sudo apt install cmake libgmp-dev libmpfr-dev zlib1g-dev
    ```

- CentOS/Fedora:
    ```bash
    sudo dnf install cmake gmp-devel mpfr-devel zlib-devel
    ```

- macOS:
    ```bash
    brew install cmake gmp mpfr
    ```

### Configuring and compiling the project

This project uses [CMake](https://cmake.org/).

Create a build directory:

```bash
mkdir build
cd build
```

Configure, and build the PrepareDecoding library and executable:

```bash
cmake ..
cmake --build . --parallel 4 --target prepare_decoding_lib
cmake --build . --parallel 4 --target prepare_decoding_exe
```

You can optionally build and run the unit tests:

```bash
cmake --build . --parallel 4 --target unit_tests
ctest --output-on-failure
```

### Running the executable

The executable does the same as the Python package, from the command line, and writes the decoding quantities, CSFS
and intervals files.
Run it with `--help` to see every option.
For example, from the `build` directory:

```bash
./exe/prepare_decoding_exe \
    --demography CEU \
    --discretization ../test/regression/input_30-100-2000.disc \
    --freqFile UKBB \
    --samples 300 \
    --outputFileRoot CEU_UKBB
```

### Testing the Python package

Install the package from the repository root, with pytest, then run the Python tests and the regression tests:

```bash
pip install . pytest
pytest test/python
cd test/regression
bash test_prepare_python.sh                                # the Python package
bash test_prepare.sh ../../build/exe/prepare_decoding_exe  # the executable, if built as above
```

`pip install .` builds the C++ code, so it needs the same compiler and libraries as above.
It is not an editable install: run it again after changing the C++ code.

## Extra tools for C++ developers

### Coverage

Configure with coverage enabled, using `g++` or `clang++`:

```bash
cmake .. -DCMAKE_BUILD_TYPE=Debug -DENABLE_COVERAGE=ON
cmake --build . --parallel 2 --target unit_tests
ctest -j2 --output-on-failure
lcov --directory . --capture --output-file coverage.info
lcov --remove coverage.info '/usr/*' '*/_deps/*' '*/test/*' --output-file coverage.info
lcov --list coverage.info
```

### Static analysis

This project is configured to work with [clang tidy](https://clang.llvm.org/extra/clang-tidy/) and [cppcheck](http://cppcheck.sourceforge.net/).
Enable the relevant option and compile with `clang++`.
Any finding fails the build, in CI too: fix it, or suppress a false positive where it occurs with a comment saying why
(see [cmake/StaticAnalysers.cmake](cmake/StaticAnalysers.cmake)).
The checks clang-tidy runs are listed in [.clang-tidy](.clang-tidy).

For clang tidy (add `-DCLANGTIDY=/path/to/clang-tidy-NN` to choose a version):

```bash
cmake .. -DCMAKE_BUILD_TYPE=Debug -DENABLE_CLANG_TIDY=ON
cmake --build . --parallel 2 --target prepare_decoding_lib prepare_decoding_exe
```

For cppcheck:

```bash
cmake .. -DCMAKE_BUILD_TYPE=Debug -DENABLE_CPPCHECK=ON
cmake --build . --parallel 2 --target prepare_decoding_lib prepare_decoding_exe
```

### Sanitisers

This project is configured to work with various LLVM sanitisers.
Enable the relevant option, compile with `clang++`, and run the unit tests.

```bash
cmake .. -DCMAKE_BUILD_TYPE=Debug -DENABLE_SANITISER_{{{SANITISER}}}=ON
cmake --build . --parallel 2 --target unit_tests
./test/unit_tests
```

where `{{{SANITISER}}}` is one of:

- [ADDRESS](https://clang.llvm.org/docs/AddressSanitizer.html)
- [LEAK](https://clang.llvm.org/docs/LeakSanitizer.html)
- [UNDEFINED_BEHAVIOUR](https://clang.llvm.org/docs/UndefinedBehaviorSanitizer.html)
- [THREAD](https://clang.llvm.org/docs/ThreadSanitizer.html)


## For developers: maintaining the project

### Versions to check occasionally

Last reviewed: December 2026.

Dependabot updates the GitHub Actions (pinned by commit SHA) weekly. Everything else below is updated by hand: check
each for a newer release every few months, and when a new Python version comes out.

| What | Version | Where it is set |
|------|---------|-----------------|
| [Eigen](https://gitlab.com/libeigen/eigen/-/releases) | 5.0.1 | [cmake/Dependencies.cmake](cmake/Dependencies.cmake) |
| [{fmt}](https://github.com/fmtlib/fmt/releases) | 12.2.1 | [cmake/Dependencies.cmake](cmake/Dependencies.cmake) |
| [cereal](https://github.com/USCiLab/cereal/releases) | 1.3.2 | [cmake/Dependencies.cmake](cmake/Dependencies.cmake) |
| [cxxopts](https://github.com/jarro2783/cxxopts/releases) | 3.3.1 | [cmake/Dependencies.cmake](cmake/Dependencies.cmake) |
| [Catch2](https://github.com/catchorg/Catch2/releases) | 3.16.1 | [cmake/Dependencies.cmake](cmake/Dependencies.cmake) |
| [pybind11](https://github.com/pybind/pybind11/releases) | 3.1.0 | [pyproject.toml](pyproject.toml) **and** [cmake/Dependencies.cmake](cmake/Dependencies.cmake): keep them equal |
| [scikit-build-core](https://github.com/scikit-build/scikit-build-core/releases) | ≥ 1.1 | [pyproject.toml](pyproject.toml): the minimum also selects its default behaviour |
| [cibuildwheel](https://github.com/pypa/cibuildwheel/releases) | 4.3.5 | [python-wheels.yml](.github/workflows/python-wheels.yml) (Dependabot) |
| [zizmor](https://github.com/zizmorcore/zizmor/releases) | 1.31.1 | [zizmor-audit.yml](.github/workflows/zizmor-audit.yml) |
| Python | 3.11 – 3.15 | see [adding a Python version](#adding-a-python-version) |
| CI runners | Ubuntu 26.04, macOS 15 | [.github/workflows](.github/workflows) |
| CI compilers | GCC 15, Clang 22 | [.github/workflows](.github/workflows) (`CXX`, and `CLANGTIDY` in static analysis) |
| macOS deployment target | 15.0 | [pyproject.toml](pyproject.toml): must match the macOS runner, as Homebrew's libraries target it |
| Minimum CMake | 3.25 | [CMakeLists.txt](CMakeLists.txt) (`cmake_minimum_required`), and this README |
| C++ standard | C++17 | [CMakeLists.txt](CMakeLists.txt) |
| GMP, MPFR, zlib | not pinned | system package managers: `apt`, `brew`, and `dnf` in the manylinux image |

### Updating a dependency

- **A C++ dependency**: in [cmake/Dependencies.cmake](cmake/Dependencies.cmake), change the archive URL and set
  `URL_HASH` to the new archive's SHA256 (download it and run `sha256sum`).
- **pybind11**: change both [pyproject.toml](pyproject.toml) and [cmake/Dependencies.cmake](cmake/Dependencies.cmake).
- **The regression reference outputs** in [test/regression](test/regression) are never regenerated just to make a test
  pass. If an update changes the output, find out why; regenerate them only for an intended change, in a commit of
  its own that says what changed.

### Adding a Python version

cibuildwheel builds wheels for every Python version that `requires-python` in [pyproject.toml](pyproject.toml)
allows, including free-threaded builds, once cibuildwheel itself supports that version. So:

- update cibuildwheel (Dependabot usually has);
- add the version's classifier to [pyproject.toml](pyproject.toml), and its column to the table in
  [PyPI_README.md](PyPI_README.md);
- consider moving [regression.yml](.github/workflows/regression.yml) and one of the `pr-build` entries in
  [python-wheels.yml](.github/workflows/python-wheels.yml) to the new version.

To drop a version, raise `requires-python` and remove its classifier.

### Making a release

- Bump the version number in [pyproject.toml](pyproject.toml) and [CMakeLists.txt](CMakeLists.txt)
- Update [RELEASE_NOTES.md](RELEASE_NOTES.md)
- Push changes and check that all [GitHub workflows](https://github.com/PalamaraLab/PrepareDecoding/actions) pass
- Tag the commit in Git using syntax `vX.Y.Z`
- Make a release on GitHub. This builds the wheels and the source distribution for every Python version, and uploads
  them to PyPI with [Trusted Publishing](https://docs.pypi.org/trusted-publishers/), through the `release` environment.


## License

This project is currently released under the GNU General Public License Version 3.
The Python wheels also contain the GMP and MPFR libraries, released under the GNU Lesser General Public License (see
[COPYING](COPYING)).
