# One test executable per module, so that ctest runs the modules in parallel.
# unit_test/<module>/<file>_test.cpp tests src/<module>/<file>.cpp;
# unit_test/diagnostics tests tools/diagnostics.

include(FetchContent)
FetchContent_Declare(googletest
    GIT_REPOSITORY https://github.com/google/googletest.git
    GIT_TAG v1.15.2)
set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(googletest)

add_library(mcaat_test_support STATIC support/test_support.cpp)
target_include_directories(mcaat_test_support PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(mcaat_test_support PUBLIC mcaat_core GTest::gtest)

function(mcaat_add_module_tests module)
    list(TRANSFORM ARGN PREPEND "${module}/")
    add_executable(mcaat_${module}_tests ${ARGN})
    target_link_libraries(mcaat_${module}_tests PRIVATE mcaat_test_support GTest::gtest_main)
    target_compile_definitions(mcaat_${module}_tests PRIVATE MCAAT_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
    add_test(NAME ${module} COMMAND mcaat_${module}_tests)
    set_tests_properties(${module} PROPERTIES TIMEOUT 120)
endfunction()

mcaat_add_module_tests(config
    argument_parser_test.cpp
    settings_test.cpp
    stopwatch_test.cpp
    system_info_test.cpp
    text_test.cpp
    value_parser_test.cpp)

mcaat_add_module_tests(io
    fastq_reads_test.cpp)

mcaat_add_module_tests(graph
    graph_builder_test.cpp
    graph_neighbors_test.cpp
    graph_types_test.cpp
    sequence_to_path_test.cpp)

mcaat_add_module_tests(crispr_arrays
    array_builder_test.cpp
    array_file_reader_test.cpp
    array_writer_test.cpp
    crispr_array_test.cpp
    coverage_filter_test.cpp
    crispr_region_test.cpp
    cycle_array_extractor_test.cpp
    cycle_cover_test.cpp
    cycle_finder_test.cpp
    cycle_search_test.cpp
    disjoint_set_test.cpp
    mapped_array_test.cpp
    graph_pruning_test.cpp
    node_bitmap_test.cpp
    sequence_ops_test.cpp
    spacer_ordering_test.cpp
    spacer_similarity_test.cpp
    start_node_finder_test.cpp)

mcaat_add_module_tests(cas
    cas_types_test.cpp
    cas_workflow_test.cpp
    cas_writer_test.cpp
    cassette_finder_test.cpp
    gene_detector_test.cpp
    gene_finder_test.cpp
    gene_scorer_test.cpp
    hmm_profile_test.cpp
    profile_library_test.cpp
    profile_sizes_test.cpp
    start_codon_finder_test.cpp
    type_classifier_test.cpp)

mcaat_add_module_tests(protospacers
    phage_curator_test.cpp
    protospacer_finder_test.cpp)

mcaat_add_module_tests(commands
    application_test.cpp
    detect_cas_command_test.cpp
    find_arrays_command_test.cpp
    phage_curate_command_test.cpp
    pipeline_test.cpp
    run_artifacts_test.cpp)

mcaat_add_module_tests(diagnostics
    cycle_conversion_test.cpp
    spacer_order_report_test.cpp)
target_link_libraries(mcaat_diagnostics_tests PRIVATE mcaat_diagnostics)
