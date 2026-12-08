[![Unit tests: Ubuntu](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/unit-ubuntu.yml/badge.svg)](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/unit-ubuntu.yml)
[![Unit tests: macOS](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/unit-macos.yml/badge.svg)](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/unit-macos.yml)
[![Regression test](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/regression.yml/badge.svg)](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/regression.yml)
[![Python wheels](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/python-wheels.yml/badge.svg)](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/python-wheels.yml)

[![Static analysis checks](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/static-analysis.yml/badge.svg)](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/static-analysis.yml)
[![Sanitiser checks](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/sanitisers.yml/badge.svg)](https://github.com/PalamaraLab/PrepareDecoding/actions/workflows/sanitisers.yml)
[![codecov](https://codecov.io/gh/PalamaraLab/PrepareDecoding/branch/main/graph/badge.svg)](https://codecov.io/gh/PalamaraLab/PrepareDecoding)

# ASMC Prepare Decoding

Prepare Decoding computes the decoding quantities that [ASMC and FastSMC](https://github.com/PalamaraLab/ASMC) use
to infer pairwise coalescence times, from a demographic model, a time discretization and allele frequencies.

This is a Python-wrapped C++ project with prebuilt CPython wheels targeting manylinux_2_28 on Linux and macOS 15.0+ on Apple Silicon.

| Platform \ CPython          | ≤3.10 | 3.11 | 3.12 | 3.13 | 3.14 | 3.15 |
|-----------------------------| ----- | ---- | ---- | ---- | ---- | ---- |
| Linux x86_64                | ❌     | ✅    | ✅    | ✅    | ✅    | ✅    |
| Linux aarch64               | ❌     | ✅    | ✅    | ✅    | ✅    | ✅    |
| macOS Apple Silicon (arm64) | ❌     | ✅    | ✅    | ✅    | ✅    | ✅    |

There are also wheels for the free-threaded builds of CPython 3.14 and 3.15, on the same platforms. The module doesn't
declare itself safe to run without the global interpreter lock, so importing it turns the GIL back on.

On other platforms, pip builds the package from its source distribution, which needs a C++17 compiler, CMake 3.25 or
later, and the GMP, MPFR and zlib development packages.


## Quickstart

### Install the Python package from PyPI

Most functionality is available through a Python package which can be installed with:

```bash
pip install asmc-preparedecoding
```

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

### Example notebook

More examples for using the Python package can be found in the following Jupyter notebook:
- [creating decoding quantities](https://github.com/PalamaraLab/PrepareDecoding/blob/main/notebooks/CreatingDecodingQuantities.ipynb)

Please note that to run the notebook you should first clone the repository and install Jupyter:

```bash
git clone https://github.com/PalamaraLab/PrepareDecoding.git
cd PrepareDecoding

pip install jupyter
jupyter-notebook notebooks/CreatingDecodingQuantities.ipynb
```

### API documentation

A description of the API can be found here:
- [api docs](https://github.com/PalamaraLab/PrepareDecoding/blob/main/docs/api.md)

### File formats

Descriptions of the file formats used can be found here:
- [file formats](https://github.com/PalamaraLab/PrepareDecoding/blob/main/docs/file_formats.md)

## License

This project is currently released under the GNU General Public License Version 3.
The wheels also contain the GMP and MPFR libraries, released under the GNU Lesser General Public License (see COPYING).
