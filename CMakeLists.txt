cmake_minimum_required(VERSION 3.12)
project(mcaat CXX C)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

option(STATIC_BUILD      "Build static executable"                          OFF)
option(SANITIZER         "Enable address/UB sanitizers"                     OFF)
option(MCAAT_NATIVE      "Tune release builds for this machine's CPU"       ON)
option(MCAAT_BUILD_TESTS "Build the unit tests (downloads GoogleTest once)" OFF)

include(cmake/Dependencies.cmake)
include(cmake/CompilerOptions.cmake)
include(cmake/Submodules.cmake)
include(cmake/Megahit.cmake)

add_subdirectory(src)

if(MCAAT_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tools)
    add_subdirectory(unit_test)
endif()
