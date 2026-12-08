# Prepare Decoding API

- [Main `prepare_decoding` method](#main-prepare_decoding-method)
  - [Demography](#demography)
  - [Discretization](#discretization)
  - [Frequencies](#frequencies)
  - [Csfs file](#csfs-file)
  - [Samples](#samples)
  - [Mutation rate](#mutation-rate)
- [The `DecodingQuantities` object](#the-decodingquantities-object)
- [Other methods](#other-methods)

Import everything from the module:

```python
from asmc.preparedecoding import *
```

## Main `prepare_decoding` method

The module `asmc.preparedecoding` contains a method `prepare_decoding` with the following signature:

```python
def prepare_decoding(
        demography: str,
        discretization: Union[list, str],
        frequencies: str,
        csfs_file: str = "",
        samples: int = 300,
        mutation_rate: float = 1.65e-8,
) -> DecodingQuantities
```

### Demography

The demography is either a path to a demography file (see [file formats](./file_formats.md#demographic-history-demo)) or a three-letter code representing a built-in demography.

Supported built-in demographies can be one of:
> ACB, ASW, BEB, CDX, CEU, CHB, CHS, CLM, ESN, FIN, GBR, GIH, GWD, IBS, ITU, JPT, KHV, LWK, MSL, MXL, PEL, PJL, PUR, STU, TSI, YRI.

### Discretization

The discretization is either a path to a discretization file (see [file formats](./file_formats.md)) or a discretization specification.

A discretization specification allows you to build a discretization with fixed values for recent times with optional additional values calculated at runtime from the coalescent distribution.
This is specified as a list of `[size, count]` pairs, with an optional final integer, e.g.:

- `[[30.0, 10]]` will create a discretization with 10 intervals of size 30, then a final interval to infinity: 11 intervals
- `[[30.0, 10], [100.0, 8]]` will create a discretization with 10 intervals of size 30, followed by 8 intervals of size 100, then a final interval to infinity: 19 intervals
- `[[30.0, 10], [100.0, 8], 25]` will create a discretization with 10 intervals of size 30, followed by 8 intervals of size 100, followed by 25 additional time points calculated from the coalescent distribution, which make 26 more intervals, the last of them to infinity: 44 intervals
- `[25]` will create a discretization with 25 time points calculated from the coalescent distribution: 26 intervals

The final integer counts time points, not intervals: there is always one more interval, which ends at infinity.
A specification of any other form raises a `ValueError`.

### Frequencies

The frequencies parameter is either a path to a frequencies file (see [file formats](./file_formats.md#frequencies-frq)) or a built-in code.

Currently, the only built-in available is 'UKBB', which uses built-in frequency information from the UK BioBank, if and only if the number of samples is one of {50, 100, 200, 300}.

### Csfs file

An optional path to a CSFS file, such as one saved with `save_csfs` (see below).
If omitted, the CSFS will be calculated at runtime.

Calculating the CSFS usually takes most of the runtime, so saving it and reusing it saves time.
The file must have been computed with the same demography, discretization, mutation rate and number of samples: if not, `prepare_decoding` raises an error saying the CSFS could not be verified.

### Samples

The number of haploid samples used for the CSFS and emission probabilities, with a default value of 300.
It is capped at the number of haploid samples in the frequencies file, and the built-in UKBB frequencies need 50, 100, 200 or 300.

### Mutation rate

The mutation rate, with a default value of 1.65e-8.


## The `DecodingQuantities` object

Calling `prepare_decoding` returns a `DecodingQuantities` object.
This can be explored, if you wish; see the [example notebook](https://github.com/PalamaraLab/PrepareDecoding/blob/main/notebooks/CreatingDecodingQuantities.ipynb).

Methods on this object allow you to save information to various files.
For a `DecodingQuantities` object `dq` you can:

- Create a file `dir/output.decodingQuantities.gz`:
    ```python
    dq.save_decoding_quantities('dir/output')
    ```

- Create a file `dir/output.csfs`:
    ```python
    dq.save_csfs('dir/output')
    ```

- Create a file `dir/output.intervalsInfo`:
    ```python
    dq.save_intervals('dir/output')
    ```

- Create a file `dir/output.disc`:
    ```python
    dq.save_discretization('dir/output')
    ```

## Other methods

You can save an in-built demography to file:

- Create file `dir/CEU.demo`:
    ```python
    save_demography('dir/', 'CEU')
    ```
