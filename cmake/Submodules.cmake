# Libraries kept as git submodules. Include after CompilerOptions.cmake so they
# are built with the same flags as MCAAT.

add_subdirectory(libs/cft)
add_subdirectory(libs/kseqpp)

set(spoa_build_exe   OFF CACHE BOOL "" FORCE)
set(spoa_build_tests OFF CACHE BOOL "" FORCE)
set(spoa_use_cereal  OFF CACHE BOOL "" FORCE)
set(spoa_use_simde   OFF CACHE BOOL "" FORCE)
add_subdirectory(libs/spoa)
