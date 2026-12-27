# All MCAAT code lives in this library, so the application and the unit tests
# link the same objects. List new files here explicitly.

add_library(mcaat_core STATIC
    cas/cas_types.cpp
    cas/cas_workflow.cpp
    cas/cas_writer.cpp
    cas/cassette_finder.cpp
    cas/gene_detector.cpp
    cas/gene_finder.cpp
    cas/gene_scorer.cpp
    cas/hmm_profile.cpp
    cas/profile_library.cpp
    cas/profile_sizes.cpp
    cas/start_codon_finder.cpp
    cas/type_classifier.cpp
    commands/application.cpp
    commands/detect_cas_command.cpp
    commands/find_arrays_command.cpp
    commands/phage_curate_command.cpp
    commands/pipeline.cpp
    commands/run_artifacts.cpp
    config/argument_parser.cpp
    config/settings.cpp
    config/stopwatch.cpp
    config/system_info.cpp
    config/text.cpp
    config/value_parser.cpp
    crispr_arrays/array_builder.cpp
    crispr_arrays/array_file_reader.cpp
    crispr_arrays/array_writer.cpp
    crispr_arrays/crispr_region.cpp
    crispr_arrays/cycle_array_extractor.cpp
    crispr_arrays/cycle_cover.cpp
    crispr_arrays/cycle_finder.cpp
    crispr_arrays/cycle_search.cpp
    crispr_arrays/graph_pruning.cpp
    crispr_arrays/sequence_ops.cpp
    crispr_arrays/spacer_ordering.cpp
    crispr_arrays/spacer_similarity.cpp
    crispr_arrays/start_node_finder.cpp
    graph/graph_builder.cpp
    graph/graph_neighbors.cpp
    graph/sequence_to_path.cpp
    io/fastq_reads.cpp
    protospacers/phage_curator.cpp
    protospacers/protospacer_finder.cpp
)

target_include_directories(mcaat_core PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}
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

add_executable(mcaat main.cpp)
target_link_libraries(mcaat PRIVATE mcaat_core)

# install.sh, the Dockerfile and the readme expect build/mcaat.
set_target_properties(mcaat PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

if(STATIC_BUILD)
    set_target_properties(mcaat PROPERTIES LINK_SEARCH_START_STATIC ON)
    target_link_options(mcaat PRIVATE -Wl,--whole-archive -lpthread -Wl,--no-whole-archive -static)
endif()
