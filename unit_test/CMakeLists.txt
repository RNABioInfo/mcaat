# One test executable per module, so that ctest runs the modules in parallel.
# unit_test/<module>/<file>_test.cpp tests src/<module>/<file>.cpp.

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
    settings_test.cpp
    system_info_test.cpp
    value_parser_test.cpp)

mcaat_add_module_tests(io
    reads_test.cpp)

mcaat_add_module_tests(graph
    array_to_nodes_test.cpp
    graph_generic_func_test.cpp
    sdbg_build_test.cpp)

mcaat_add_module_tests(crispr_array
    cycle_finder_test.cpp
    disjoint_set_test.cpp
    evaluation_test.cpp
    filters_test.cpp
    post_processing_test.cpp
    sequence_ops_test.cpp
    spacer_ordering_test.cpp)

mcaat_add_module_tests(cas
    buckets_test.cpp
    cas_cassette_detection_test.cpp
    cas_gene_detector_test.cpp
    cas_scoring_test.cpp
    cas_start_codons_test.cpp
    cas_type_rules_test.cpp
    cas_types_test.cpp
    cas_workflow_test.cpp
    cas_writer_test.cpp
    filtered_array_test.cpp
    profile_test.cpp)

mcaat_add_module_tests(protospacer_detection
    isolate_protospacers_test.cpp
    phage_curator_test.cpp)

mcaat_add_module_tests(pipeline
    pipeline_test.cpp
    run_artifacts_test.cpp)

mcaat_add_module_tests(diagnostics
    cycle_utils_test.cpp
    run_and_debug_test.cpp)

mcaat_add_module_tests(cli
    application_test.cpp
    argument_parser_test.cpp
    detect_cas_command_test.cpp
    find_arrays_command_test.cpp
    phage_curate_command_test.cpp)
