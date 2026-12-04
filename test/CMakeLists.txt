# This file is part of https://github.com/PalamaraLab/PrepareDecoding which is released under the GPL-3.0 license.
# See accompanying LICENSE and COPYING for copyright notice and full details.

set(
        test_src
        tests.cpp
        TestCsfs.cpp
        TestCsfsEntry.cpp
        TestData.cpp
        TestDefaultDemographies.cpp
        TestPrepareDecoding.cpp
        TestThinParameterTypes.cpp
        TestUtils.cpp
)

add_executable(unit_tests ${test_src})
target_compile_definitions(unit_tests PRIVATE PREPARE_DECODING_TEST_DIR="${CMAKE_CURRENT_LIST_DIR}")
target_link_libraries(unit_tests PRIVATE prepare_decoding_lib project_warnings project_settings Catch2::Catch2WithMain)

# Static analysis covers the library and executable, not the tests
set_target_properties(unit_tests PROPERTIES CXX_CLANG_TIDY "" CXX_CPPCHECK "")

# automatically discover tests
list(APPEND CMAKE_MODULE_PATH ${Catch2_SOURCE_DIR}/extras)
include(CTest)
include(Catch)
catch_discover_tests(unit_tests)
