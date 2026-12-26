# MEGAHIT ships as an application; build the parts MCAAT uses as a static library.

set(MEGAHIT_SRC "${CMAKE_SOURCE_DIR}/libs/megahit/src")

file(GLOB_RECURSE SDBG_SOURCE    "${MEGAHIT_SRC}/sdbg/*.cpp")
file(GLOB_RECURSE ASMBL_SOURCE   "${MEGAHIT_SRC}/assembly/*.cpp")
file(GLOB_RECURSE IDBA_SOURCE    "${MEGAHIT_SRC}/idba/*.cpp")
file(GLOB_RECURSE SEQ_SOURCE     "${MEGAHIT_SRC}/sequence/*.cpp")
file(GLOB_RECURSE CX1_SOURCE     "${MEGAHIT_SRC}/sorting/*.cpp")
file(GLOB_RECURSE TOOLKIT_SOURCE "${MEGAHIT_SRC}/tools/*.cpp")

set(MEGAHIT_EXTRAS
    ${MEGAHIT_SRC}/main_assemble.cpp
    ${MEGAHIT_SRC}/main_buildlib.cpp
    ${MEGAHIT_SRC}/main_iterate.cpp
    ${MEGAHIT_SRC}/main_sdbg_build.cpp
    ${MEGAHIT_SRC}/utils/options_description.cpp
)

set(MEGAHIT_SOURCES
    ${SDBG_SOURCE}
    ${ASMBL_SOURCE}
    ${IDBA_SOURCE}
    ${SEQ_SOURCE}
    ${CX1_SOURCE}
    ${TOOLKIT_SOURCE}
    ${MEGAHIT_EXTRAS}
)

add_library(megahit_core STATIC ${MEGAHIT_SOURCES})
target_include_directories(megahit_core PUBLIC ${MEGAHIT_SRC})
target_link_libraries(megahit_core PUBLIC ${ZLIB_LIBRARIES} OpenMP::OpenMP_CXX)
