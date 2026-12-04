# This file is part of https://github.com/PalamaraLab/PrepareDecoding which is released under the GPL-3.0 license.
# See accompanying LICENSE and COPYING for copyright notice and full details.

cmake_minimum_required(VERSION 3.16)
message(STATUS "Using CMake version ${CMAKE_VERSION}")

set (CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${CMAKE_CURRENT_SOURCE_DIR}/cmake)

project(PrepareDecoding LANGUAGES CXX VERSION 2.2.5)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Link this 'library' to set the C++ standard / compile-time options requested
include(cmake/ProjectSettings.cmake)
add_library(project_settings INTERFACE)
target_compile_features(project_settings INTERFACE cxx_std_17)

# Link this 'library' to use the warnings specified in CompilerWarnings.cmake
add_library(project_warnings INTERFACE)
include(cmake/CompilerWarnings.cmake)
set_project_warnings(project_warnings)

# Sanitiser options if supported by compiler
include(cmake/Sanitisers.cmake)
enable_sanitisers(project_settings)

option(BUILD_SHARED_LIBS "Enable compilation of shared libraries" OFF)
option(ENABLE_TESTING "Enable Test Builds" ON)

# Fetch dependencies before enabling static analysis, so that clang-tidy and cppcheck don't analyse their sources
include(cmake/Dependencies.cmake)

# allow for static analysis options
include(cmake/StaticAnalysers.cmake)

add_subdirectory(src)
add_subdirectory(exe)

if(ENABLE_TESTING)
    enable_testing()
    add_subdirectory(test)
endif()

option(ENABLE_UNITY "Enable Unity builds of projects" OFF)
if(ENABLE_UNITY)
    # Add for any project you want to apply unity builds for
    set_target_properties(intro PROPERTIES UNITY_BUILD ON)
endif()

add_library(asmc::prepare_decoding ALIAS prepare_decoding_lib)
add_library(asmc::project_warnings ALIAS project_warnings)
add_library(asmc::project_settings ALIAS project_settings)
add_library(asmc::smcpp_lib ALIAS smcpp_lib)
add_executable(asmc::prepare_decoding_exe ALIAS prepare_decoding_exe)
