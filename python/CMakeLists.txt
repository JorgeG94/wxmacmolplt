# Python module macmolplt._core (nanobind), linked statically with the core.

find_package(Python 3.9 REQUIRED COMPONENTS Interpreter Development.Module)
if(NOT nanobind_DIR)
    execute_process(
        COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
        OUTPUT_STRIP_TRAILING_WHITESPACE OUTPUT_VARIABLE nanobind_DIR)
endif()
find_package(nanobind CONFIG REQUIRED)

set_target_properties(macmolplt_core PROPERTIES POSITION_INDEPENDENT_CODE ON)

nanobind_add_module(_core NB_STATIC src/bindings.cpp)
target_link_libraries(_core PRIVATE macmolplt_core)
mmp_enable_warnings(_core)

# A usable package in the build tree (build/python/macmolplt), for the tests.
set(MMP_PY_BUILD_DIR ${CMAKE_BINARY_DIR}/python/macmolplt)
set_target_properties(_core PROPERTIES LIBRARY_OUTPUT_DIRECTORY ${MMP_PY_BUILD_DIR})
configure_file(macmolplt/__init__.py ${MMP_PY_BUILD_DIR}/__init__.py COPYONLY)
configure_file(${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml
    ${MMP_PY_BUILD_DIR}/MacMolPlt.Prefs.xml COPYONLY)

# pip install (scikit-build-core) puts the module and data in the package.
if(SKBUILD)
    install(TARGETS _core LIBRARY DESTINATION macmolplt)
    install(FILES ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml DESTINATION macmolplt)
endif()

if(MMP_BUILD_TESTS)
    add_test(NAME python/macmolplt
        COMMAND ${Python_EXECUTABLE} -m pytest -q ${CMAKE_CURRENT_SOURCE_DIR}/tests
        WORKING_DIRECTORY ${PROJECT_SOURCE_DIR})
    set_tests_properties(python/macmolplt PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python;MMP_SOURCE_DIR=${PROJECT_SOURCE_DIR}")
endif()
