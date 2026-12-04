# This file is part of https://github.com/PalamaraLab/PrepareDecoding which is released under the GPL-3.0 license.
# See accompanying LICENSE and COPYING for copyright notice and full details.

# Header-only and small C++ dependencies, fetched at configure time and pinned by hash. GMP, MPFR and zlib come from
# the system package manager (see src/CMakeLists.txt).

include(FetchContent)
set(FETCHCONTENT_QUIET ON)

# Give extracted files the time of extraction, so changing a URL triggers a rebuild
if(POLICY CMP0135)
    cmake_policy(SET CMP0135 NEW)
endif()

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
)
FetchContent_MakeAvailable(fmt)
set_target_properties(fmt PROPERTIES POSITION_INDEPENDENT_CODE ON)

# Skip cereal's tests, sandbox and documentation, which need Boost.
set(JUST_INSTALL_CEREAL ON CACHE BOOL "" FORCE)
FetchContent_Declare(
        cereal
        URL https://github.com/USCiLab/cereal/archive/refs/tags/v1.3.2.tar.gz
        URL_HASH SHA256=16a7ad9b31ba5880dac55d62b5d6f243c3ebc8d46a3514149e56b5e7ea81f85f
)
FetchContent_MakeAvailable(cereal)

FetchContent_Declare(
        cxxopts
        URL https://github.com/jarro2783/cxxopts/archive/refs/tags/v3.3.1.tar.gz
        URL_HASH SHA256=3bfc70542c521d4b55a46429d808178916a579b28d048bd8c727ee76c39e2072
)
FetchContent_MakeAvailable(cxxopts)

# Treat the fetched headers as system headers, as they were when provided by vcpkg, so that our warnings (errors by
# default) are not raised for code we don't own.
foreach(dependency fmt cereal cxxopts)
    get_target_property(include_dirs ${dependency} INTERFACE_INCLUDE_DIRECTORIES)
    set_target_properties(${dependency} PROPERTIES INTERFACE_SYSTEM_INCLUDE_DIRECTORIES "${include_dirs}")
endforeach()
