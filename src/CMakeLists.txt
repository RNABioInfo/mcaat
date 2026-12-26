# All MCAAT code lives in this library, so the application and the unit tests
# link the same objects. List new files here explicitly.

add_library(mcaat_core STATIC
    cas/buckets.cpp
    cas/cas_cassette_detection.cpp
    cas/cas_gene_detector.cpp
    cas/cas_scoring.cpp
    cas/cas_start_codons.cpp
    cas/cas_type_rules.cpp
    cas/cas_types.cpp
    cas/cas_workflow.cpp
    cas/cas_writer.cpp
    cas/profile.cpp
    cli/application.cpp
    cli/argument_parser.cpp
    cli/detect_cas_command.cpp
    cli/find_arrays_command.cpp
    cli/phage_curate_command.cpp
    config/settings.cpp
    config/system_info.cpp
    config/value_parser.cpp
    crispr_array/cycle_finder.cpp
    crispr_array/evaluation.cpp
    crispr_array/filters.cpp
    crispr_array/post_processing.cpp
    crispr_array/sequence_ops.cpp
    crispr_array/spacer_ordering.cpp
    diagnostics/cycle_utils.cpp
    diagnostics/run_and_debug.cpp
    graph/array_to_nodes.cpp
    graph/graph_generic_func.cpp
    graph/sdbg_build.cpp
    io/reads.cpp
    pipeline/pipeline.cpp
    pipeline/run_artifacts.cpp
    protospacer_detection/isolate_protospacers.cpp
    protospacer_detection/phage_curator.cpp
)

target_include_directories(mcaat_core PUBLIC
    ${CMAKE_SOURCE_DIR}/include
    ${CMAKE_SOURCE_DIR}/libs/cft/src
    ${CMAKE_SOURCE_DIR}/libs/kseqpp/include
    ${CMAKE_SOURCE_DIR}/libs/spoa/include
)

# parallel_hashmap comes from MEGAHIT's source tree. Do not add a second copy:
# SDBG stores a phmap map, so two versions give the class two memory layouts.
target_link_libraries(mcaat_core PUBLIC
    megahit_core
    spoa::spoa
    fmt::fmt
    OpenMP::OpenMP_CXX
)
