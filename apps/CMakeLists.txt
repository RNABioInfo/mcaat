add_executable(mcaat mcaat/main.cpp)
target_link_libraries(mcaat PRIVATE mcaat_core)

# install.sh, the Dockerfile and the readme expect build/mcaat.
set_target_properties(mcaat PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

if(STATIC_BUILD)
    set_target_properties(mcaat PROPERTIES LINK_SEARCH_START_STATIC ON)
    target_link_options(mcaat PRIVATE -Wl,--whole-archive -lpthread -Wl,--no-whole-archive -static)
endif()
