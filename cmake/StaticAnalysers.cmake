# This file is part of https://github.com/PalamaraLab/PrepareDecoding which is released under the GPL-3.0 license.
# See accompanying LICENSE and COPYING for copyright notice and full details.

# Based on https://github.com/lefticus/cpp_starter_project

option(ENABLE_CPPCHECK "Enable static analysis with cppcheck" OFF)
option(ENABLE_CLANG_TIDY "Enable static analysis with clang-tidy" OFF)

# Both analysers fail the build on any finding. Suppress a false positive where it occurs, with a comment saying why:
# `// cppcheck-suppress <id>` on the line above, or `// NOLINT(<check>)` on the line itself.

if(ENABLE_CPPCHECK)
  find_program(CPPCHECK cppcheck)
  if(CPPCHECK)
    set(CMAKE_CXX_CPPCHECK
        ${CPPCHECK}
        --enable=warning,style,performance,portability
        --inconclusive
        --inline-suppr
        --error-exitcode=1
        # Suggestions to return members by const reference, or make member functions const, that would change the API
        --suppress=returnByReference
        --suppress=functionConst
        --suppress=useStlAlgorithm
        --suppress=unmatchedSuppression)
    message(STATUS "Using cppcheck ${CPPCHECK}")
  else()
    message(SEND_ERROR "cppcheck requested but executable not found")
  endif()
endif()

if(ENABLE_CLANG_TIDY)
  # Pass -DCLANGTIDY=<path> to choose a specific version
  find_program(CLANGTIDY NAMES clang-tidy)
  if(CLANGTIDY)
    set(CMAKE_CXX_CLANG_TIDY ${CLANGTIDY} -extra-arg=-Wno-unknown-warning-option)
    message(STATUS "Using clang-tidy ${CLANGTIDY}")
  else()
    message(SEND_ERROR "clang-tidy requested but executable not found")
  endif()
endif()
