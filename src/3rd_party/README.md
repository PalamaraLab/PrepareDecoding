# smcpp and MPFR

Code from the [smcpp](https://github.com/popgenmethods/smcpp) project in this directory is reproduced and modified under the terms of the GPL-3.0 License (see accompanying [license file](LICENSE.md)).

The file [mpreal.h](mpreal.h) (part of MPFR C++) is also from the [smcpp](https://github.com/popgenmethods/smcpp) repository and is, itself, reproduced under the GPL-3.0 License.

## Changes

- `smcpp.cpp`: `Eigen::NumTraits<mpq_class>` declares `Literal` as `mpq_class`. It inherits from `NumTraits<long long>`, so `Literal` was `long long`. Eigen 5 promotes a scalar operand to `Literal` when multiplying it with a matrix, and a GMP expression such as `alpha * x` doesn't convert to `long long`, so matrix products of `mpq_class` failed to compile.
