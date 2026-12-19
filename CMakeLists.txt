cmake_minimum_required(VERSION 3.21)

project(wxmacmolplt
    VERSION 7.7.3
    DESCRIPTION "Molecular visualization for GAMESS and other quantum chemistry codes"
    LANGUAGES C CXX)

if(APPLE)
    enable_language(OBJCXX)   # src/MacHeadless.mm
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING "Build type" FORCE)
endif()

# --- Dependencies -----------------------------------------------------------

find_package(wxWidgets 3.2 REQUIRED COMPONENTS gl adv html core base)
find_package(OpenGL REQUIRED)
find_package(GLEW REQUIRED)

add_subdirectory(src)

# --- Tests ------------------------------------------------------------------

option(MMP_BUILD_TESTS "Build and register the tests with CTest" ON)
if(MMP_BUILD_TESTS)
    enable_testing()

    # The core library on its own: reads files without the app or renderer.
    add_executable(core_reader_test tests/core/core_reader_test.cpp)
    target_link_libraries(core_reader_test PRIVATE macmolplt_core)
    add_test(NAME core/readers
        COMMAND core_reader_test
            ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml ${PROJECT_SOURCE_DIR})

    find_package(Python3 COMPONENTS Interpreter)
    if(Python3_FOUND)
        file(STRINGS ${PROJECT_SOURCE_DIR}/tests/golden/manifest.txt MMP_GOLDEN_LINES)
        foreach(line IN LISTS MMP_GOLDEN_LINES)
            string(REGEX REPLACE "#.*" "" line "${line}")
            string(STRIP "${line}" input)
            if(input)
                get_filename_component(name "${input}" NAME)
                add_test(NAME golden/${name}
                    COMMAND Python3::Interpreter
                        ${PROJECT_SOURCE_DIR}/tests/golden/run_goldens.py
                        --app $<TARGET_FILE:wxmacmolplt> ${input})
            endif()
        endforeach()
    else()
        message(STATUS "Python 3 not found; golden tests disabled")
    endif()
endif()

# --- Summary ----------------------------------------------------------------

message(STATUS "")
message(STATUS "wxMacMolPlt ${PROJECT_VERSION}")
message(STATUS "  Build type:    ${CMAKE_BUILD_TYPE}")
message(STATUS "  wxWidgets:     ${wxWidgets_VERSION_STRING}")
message(STATUS "")
