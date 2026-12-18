cmake_minimum_required(VERSION 3.21)

project(wxmacmolplt
    VERSION 7.7.3
    DESCRIPTION "Molecular visualization for GAMESS and other quantum chemistry codes"
    LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING "Build type" FORCE)
endif()

option(MMP_USE_SYSTEM_GLEW "Use the system GLEW instead of the bundled copy" ON)

# --- Dependencies -----------------------------------------------------------

find_package(wxWidgets REQUIRED COMPONENTS gl adv html core base)
find_package(OpenGL REQUIRED)

set(MMP_SYSTEM_GLEW OFF)
if(MMP_USE_SYSTEM_GLEW)
    find_package(GLEW QUIET)
    if(GLEW_FOUND)
        set(MMP_SYSTEM_GLEW ON)
    else()
        message(STATUS "System GLEW not found; using bundled copy")
    endif()
endif()

add_subdirectory(src)

# --- Tests ------------------------------------------------------------------

option(MMP_BUILD_TESTS "Register the golden-output regression tests with CTest" ON)
if(MMP_BUILD_TESTS)
    find_package(Python3 COMPONENTS Interpreter)
    if(Python3_FOUND)
        enable_testing()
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
message(STATUS "  System GLEW:   ${MMP_SYSTEM_GLEW}")
message(STATUS "")
