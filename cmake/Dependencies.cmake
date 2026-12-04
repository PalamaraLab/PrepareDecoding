# This file is part of https://github.com/PalamaraLab/PrepareDecoding which is released under the GPL-3.0 license.
# See accompanying LICENSE and COPYING for copyright notice and full details.

# C++ dependencies, fetched at configure time and pinned by hash. GMP, MPFR and zlib come from the system package
# manager (see src/CMakeLists.txt). To update one, change its URL and set URL_HASH to the new archive's SHA256
# (download it and run `sha256sum`), then update the versions table in README.md.
#
# SYSTEM marks each dependency's headers as system headers, so our warnings (errors by default) are not raised for code
# we don't own.

include(FetchContent)
set(FETCHCONTENT_QUIET ON)

# Eigen: header-only. We need only the headers, not the tests, documentation and BLAS/LAPACK builds its own
# CMakeLists.txt configures, so point SOURCE_SUBDIR at a directory with no CMakeLists.txt: FetchContent then only
# downloads the headers, and we define the Eigen3::Eigen target ourselves.
FetchContent_Declare(
        eigen
        URL https://gitlab.com/libeigen/eigen/-/archive/5.0.1/eigen-5.0.1.tar.gz
        URL_HASH SHA256=e9c326dc8c05cd1e044c71f30f1b2e34a6161a3b6ecf445d56b53ff1669e3dec
        SOURCE_SUBDIR do-not-add-subdirectory
)
FetchContent_MakeAvailable(eigen)
add_library(eigen_headers INTERFACE)
target_include_directories(eigen_headers SYSTEM INTERFACE ${eigen_SOURCE_DIR})
add_library(Eigen3::Eigen ALIAS eigen_headers)

FetchContent_Declare(
        fmt
        URL https://github.com/fmtlib/fmt/archive/refs/tags/12.2.1.tar.gz
        URL_HASH SHA256=449374d74f31b67796dece454d59b93e6f1538efcce0e9ac78000c98142c139e
        SYSTEM
)
FetchContent_MakeAvailable(fmt)
set_target_properties(fmt PROPERTIES POSITION_INDEPENDENT_CODE ON)

# Skip cereal's tests, sandbox and documentation, which need Boost.
set(JUST_INSTALL_CEREAL ON CACHE BOOL "" FORCE)
FetchContent_Declare(
        cereal
        URL https://github.com/USCiLab/cereal/archive/refs/tags/v1.3.2.tar.gz
        URL_HASH SHA256=16a7ad9b31ba5880dac55d62b5d6f243c3ebc8d46a3514149e56b5e7ea81f85f
        SYSTEM
)
FetchContent_MakeAvailable(cereal)

FetchContent_Declare(
        cxxopts
        URL https://github.com/jarro2783/cxxopts/archive/refs/tags/v3.3.1.tar.gz
        URL_HASH SHA256=3bfc70542c521d4b55a46429d808178916a579b28d048bd8c727ee76c39e2072
        SYSTEM
)
FetchContent_MakeAvailable(cxxopts)

if(ENABLE_TESTING)
    FetchContent_Declare(
            Catch2
            URL https://github.com/catchorg/Catch2/archive/refs/tags/v3.16.1.tar.gz
            URL_HASH SHA256=d16bd1b8b2364918bd472cb216394acb93bde6784890df0d91bccfb3f28d777d
            SYSTEM
    )
    FetchContent_MakeAvailable(Catch2)
endif()

if(PREPARE_DECODING_PYTHON_BINDINGS)
    # Find Python with CMake's FindPython module rather than pybind11's deprecated fallback
    set(PYBIND11_FINDPYTHON ON)
    if(PREPARE_DECODING_BUILDING_FROM_PYPROJECT)
        # pip has installed the pybind11 that pyproject.toml pins: keep the version below in step with it
        find_package(pybind11 CONFIG REQUIRED)
    else()
        FetchContent_Declare(
                pybind11
                URL https://github.com/pybind/pybind11/archive/refs/tags/v3.1.0.tar.gz
                URL_HASH SHA256=ef712655692a2e9bf7bb7874c022564a45f91d847ddee987e720cd9e28849665
                SYSTEM
        )
        FetchContent_MakeAvailable(pybind11)
    endif()
endif()
