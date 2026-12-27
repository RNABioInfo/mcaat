# Developer code. Not part of the mcaat program; built together with its tests.
add_library(mcaat_diagnostics STATIC
    diagnostics/cycle_conversion.cpp
    diagnostics/spacer_order_report.cpp
)
target_include_directories(mcaat_diagnostics PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(mcaat_diagnostics PUBLIC mcaat_core)
