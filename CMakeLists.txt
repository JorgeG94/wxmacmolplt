cmake_minimum_required(VERSION 3.21)

project(wxmacmolplt
    VERSION 7.7.3
    DESCRIPTION "Molecular visualization for GAMESS and other quantum chemistry codes"
    LANGUAGES C CXX)

# MMP_BUILD_APP=OFF builds only libmacmolplt (the core library) and its
# tests: no wxWidgets, OpenGL or GLEW needed.
option(MMP_BUILD_APP "Build the wxMacMolPlt application" ON)

if(APPLE AND MMP_BUILD_APP)
    enable_language(OBJCXX)   # src/app/MacHeadless.mm
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Warnings of our own code. On GCC and Clang every first-party target gets
# -Wall -Wextra through mmp_enable_warnings(), and -Werror unless
# MMP_WARNINGS_AS_ERRORS is OFF. Third-party code (third_party/, nanobind)
# never gets it. MSVC is not covered here; it keeps /WX on the files and
# tests that list it (MMP_WERROR_CHANGED_FILES in src/CMakeLists.txt).
option(MMP_WARNINGS_AS_ERRORS "Build our own code with -Wall -Wextra -Werror (GCC/Clang)" ON)
function(mmp_enable_warnings target)
    if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
        target_compile_options(${target} PRIVATE $<$<COMPILE_LANGUAGE:CXX>:-Wall -Wextra>)
        if(MMP_WARNINGS_AS_ERRORS)
            target_compile_options(${target} PRIVATE $<$<COMPILE_LANGUAGE:CXX>:-Werror>)
        endif()
    endif()
endfunction()

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING "Build type" FORCE)
endif()

# --- Dependencies -----------------------------------------------------------

if(MMP_BUILD_APP)
    find_package(wxWidgets 3.2 REQUIRED COMPONENTS gl adv html core base)
    find_package(OpenGL REQUIRED)
    find_package(GLEW REQUIRED)
endif()

add_subdirectory(src)

# --- Tests ------------------------------------------------------------------

option(MMP_BUILD_TESTS "Build and register the tests with CTest" ON)
if(MMP_BUILD_TESTS)
    enable_testing()

    # The core library on its own: reads files without the app or renderer.
    add_executable(core_reader_test tests/core/core_reader_test.cpp)
    target_link_libraries(core_reader_test PRIVATE macmolplt_core)
    add_executable(scene_dump tests/core/scene_dump.cpp)
    target_link_libraries(scene_dump PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_reader_test PRIVATE /WX)
        target_compile_options(scene_dump PRIVATE /WX)
    endif()
    add_executable(fragment_dump tests/core/fragment_dump.cpp)
    target_link_libraries(fragment_dump PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(fragment_dump PRIVATE /WX)
    endif()
    # The fragmenter translated from metalquicha: its own tests.
    add_executable(core_fragmenter_test tests/core/core_fragmenter_test.cpp)
    target_link_libraries(core_fragmenter_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_fragmenter_test PRIVATE /WX)
    endif()
    add_test(NAME core/fragmenter COMMAND core_fragmenter_test)
    add_executable(core_frame_fragmenter_test tests/core/core_frame_fragmenter_test.cpp)
    target_link_libraries(core_frame_fragmenter_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_frame_fragmenter_test PRIVATE /WX)
    endif()
    add_test(NAME core/frame-fragmenter
        COMMAND core_frame_fragmenter_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml
            ${PROJECT_SOURCE_DIR}/tests/golden/inputs)
    add_executable(core_reader_errors_test tests/core/core_reader_errors_test.cpp)
    target_link_libraries(core_reader_errors_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_reader_errors_test PRIVATE /WX)
    endif()
    add_test(NAME core/reader-errors
        COMMAND core_reader_errors_test
            ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml ${PROJECT_SOURCE_DIR})
    add_executable(core_spectra_test tests/core/core_spectra_test.cpp)
    target_link_libraries(core_spectra_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_spectra_test PRIVATE /WX)
    endif()
    add_test(NAME core/spectra
        COMMAND core_spectra_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml
            ${PROJECT_SOURCE_DIR}/tests/golden/inputs)

    add_executable(core_reader_input_defects_test tests/core/core_reader_input_defects_test.cpp)
    target_link_libraries(core_reader_input_defects_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_reader_input_defects_test PRIVATE /WX)
    endif()
    add_test(NAME core/reader-input-defects
        COMMAND core_reader_input_defects_test
            ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml ${PROJECT_SOURCE_DIR})
    # Normal modes reconstructed from a Hessian, on spring models.
    add_executable(core_hessian_modes_test tests/core/core_hessian_modes_test.cpp)
    target_link_libraries(core_hessian_modes_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_hessian_modes_test PRIVATE /WX)
    endif()
    add_test(NAME core/hessian-modes COMMAND core_hessian_modes_test)
    # The Universal Force Field: atom types, energies and gradients.
    add_executable(core_force_field_test tests/core/core_force_field_test.cpp)
    target_link_libraries(core_force_field_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_force_field_test PRIVATE /WX)
    endif()
    add_test(NAME core/force-field
        COMMAND core_force_field_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml)
    # Moving the atoms of a force field to the nearest minimum.
    add_executable(core_minimizer_test tests/core/core_minimizer_test.cpp)
    target_link_libraries(core_minimizer_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_minimizer_test PRIVATE /WX)
    endif()
    add_test(NAME core/minimizer COMMAND core_minimizer_test)
    # The list of orbitals the Orbitals window shows.
    add_executable(core_orbital_levels_test tests/core/core_orbital_levels_test.cpp)
    target_link_libraries(core_orbital_levels_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_orbital_levels_test PRIVATE /WX)
    endif()
    add_test(NAME core/orbital-levels COMMAND core_orbital_levels_test)
    # Quasi-atomic orbitals: what their labels say and which orbital each is bonded to.
    add_executable(core_quasi_atomic_test tests/core/core_quasi_atomic_test.cpp)
    target_link_libraries(core_quasi_atomic_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_quasi_atomic_test PRIVATE /WX)
    endif()
    add_test(NAME core/quasi-atomic COMMAND core_quasi_atomic_test)
    # Fragments of metalquicha decks and FMO ids, and how they follow edits.
    add_executable(core_fragmentation_test tests/core/core_fragmentation_test.cpp)
    target_link_libraries(core_fragmentation_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_fragmentation_test PRIVATE /WX)
    endif()
    add_test(NAME core/fragmentation
        COMMAND core_fragmentation_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml
            ${PROJECT_SOURCE_DIR}/tests/golden/inputs)
    # metalquicha and terco files, and the trajectory xyz both write.
    add_executable(core_program_readers_test tests/core/core_program_readers_test.cpp)
    target_link_libraries(core_program_readers_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_program_readers_test PRIVATE /WX)
    endif()
    add_test(NAME core/program-readers
        COMMAND core_program_readers_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml
            ${PROJECT_SOURCE_DIR}/tests/golden/inputs)
    # The metalquicha and terco input writers and what the programs refuse.
    add_executable(core_program_input_test tests/core/core_program_input_test.cpp)
    target_link_libraries(core_program_input_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_program_input_test PRIVATE /WX)
    endif()
    add_test(NAME core/program-input
        COMMAND core_program_input_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml)
    # How metalquicha and terco are run and their output shown.
    add_executable(core_program_run_test tests/core/core_program_run_test.cpp)
    target_link_libraries(core_program_run_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_program_run_test PRIVATE /WX)
    endif()
    add_test(NAME core/program-run COMMAND core_program_run_test)
    # Compile-only: each header listed is the first include of its own file.
    add_executable(core_headers_test tests/core/headers/main.cpp
        tests/core/headers/first_xml.cpp tests/core/headers/first_gradient.cpp
        tests/core/headers/first_internals.cpp)
    target_link_libraries(core_headers_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_headers_test PRIVATE /WX)
    endif()
    add_test(NAME core/headers COMMAND core_headers_test)
    add_executable(core_dump tests/core/core_dump.cpp)
    target_link_libraries(core_dump PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_dump PRIVATE /WX)
    endif()
    add_test(NAME core/readers
        COMMAND core_reader_test
            ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml ${PROJECT_SOURCE_DIR})
    add_executable(core_camera_test tests/core/core_camera_test.cpp)
    target_link_libraries(core_camera_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_camera_test PRIVATE /WX)
    endif()
    add_test(NAME core/camera COMMAND core_camera_test)
    add_executable(core_basis_test tests/core/core_basis_test.cpp)
    target_link_libraries(core_basis_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_basis_test PRIVATE /WX)
    endif()
    add_test(NAME core/basis
        COMMAND core_basis_test
            ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml ${PROJECT_SOURCE_DIR})
    add_executable(core_surface_identity_test tests/core/core_surface_identity_test.cpp)
    target_link_libraries(core_surface_identity_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_surface_identity_test PRIVATE /WX)
    endif()
    add_test(NAME core/surface-identity
        COMMAND core_surface_identity_test
            ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml
            ${PROJECT_SOURCE_DIR}/samples/water.log)

    add_executable(core_surface_storage_test tests/core/core_surface_storage_test.cpp)
    target_link_libraries(core_surface_storage_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_surface_storage_test PRIVATE /WX)
    endif()
    add_test(NAME core/surface-storage
        COMMAND core_surface_storage_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml)

    add_executable(core_frame_storage_test tests/core/core_frame_storage_test.cpp)
    target_link_libraries(core_frame_storage_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_frame_storage_test PRIVATE /WX)
    endif()
    add_test(NAME core/frame-storage
        COMMAND core_frame_storage_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml)

    add_executable(core_frame_list_test tests/core/core_frame_list_test.cpp)
    target_link_libraries(core_frame_list_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_frame_list_test PRIVATE /WX)
    endif()
    add_test(NAME core/frame-list COMMAND core_frame_list_test)

    add_executable(core_frame_path_test tests/core/core_frame_path_test.cpp)
    target_link_libraries(core_frame_path_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_frame_path_test PRIVATE /WX)
    endif()
    add_test(NAME core/frame-path
        COMMAND core_frame_path_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml)

    add_executable(core_surface_move_test tests/core/core_surface_move_test.cpp)
    target_link_libraries(core_surface_move_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_surface_move_test PRIVATE /WX)
    endif()
    add_test(NAME core/surface-move
        COMMAND core_surface_move_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml
            ${PROJECT_SOURCE_DIR}/samples/water.log)

    add_executable(core_geometries_test tests/core/core_geometries_test.cpp)
    target_link_libraries(core_geometries_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_geometries_test PRIVATE /WX)
    endif()
    add_test(NAME core/geometries COMMAND core_geometries_test)

    add_executable(core_basis_labels_test tests/core/core_basis_labels_test.cpp)
    target_link_libraries(core_basis_labels_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_basis_labels_test PRIVATE /WX)
    endif()
    add_test(NAME core/basis-labels COMMAND core_basis_labels_test)

    add_executable(core_svd_test tests/core/core_svd_test.cpp)
    target_link_libraries(core_svd_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_svd_test PRIVATE /WX)
    endif()
    add_test(NAME core/svd COMMAND core_svd_test)

    add_executable(core_rotate_vectors_test tests/core/core_rotate_vectors_test.cpp)
    target_link_libraries(core_rotate_vectors_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_rotate_vectors_test PRIVATE /WX)
    endif()
    add_test(NAME core/rotate-vectors
        COMMAND core_rotate_vectors_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml
            ${PROJECT_SOURCE_DIR})

    add_executable(core_zmatrix_test tests/core/core_zmatrix_test.cpp)
    target_link_libraries(core_zmatrix_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_zmatrix_test PRIVATE /WX)
    endif()
    add_test(NAME core/zmatrix
        COMMAND core_zmatrix_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml)

    add_executable(core_reaction_path_test tests/core/core_reaction_path_test.cpp)
    target_link_libraries(core_reaction_path_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_reaction_path_test PRIVATE /WX)
    endif()
    add_test(NAME core/reaction_path
        COMMAND core_reaction_path_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml)

    add_executable(core_transition_state_test tests/core/core_transition_state_test.cpp)
    target_link_libraries(core_transition_state_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_transition_state_test PRIVATE /WX)
    endif()
    add_test(NAME core/transition_state
        COMMAND core_transition_state_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml
            ${PROJECT_SOURCE_DIR}/tests/golden/inputs/gamess)

    add_executable(core_memory_error_test tests/core/core_memory_error_test.cpp)
    target_link_libraries(core_memory_error_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_memory_error_test PRIVATE /WX)
    endif()
    add_test(NAME core/memory-error COMMAND core_memory_error_test)

    add_executable(core_setbonds_test tests/core/core_setbonds_test.cpp)
    target_link_libraries(core_setbonds_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_setbonds_test PRIVATE /WX)
    endif()
    add_test(NAME core/setbonds
        COMMAND core_setbonds_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml)

    add_executable(core_surface_update_test tests/core/core_surface_update_test.cpp)
    target_link_libraries(core_surface_update_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_surface_update_test PRIVATE /WX)
    endif()
    add_test(NAME core/surface-update
        COMMAND core_surface_update_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml)

    add_executable(core_density_grids_test tests/core/core_density_grids_test.cpp)
    target_link_libraries(core_density_grids_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_density_grids_test PRIVATE /WX)
    endif()
    add_test(NAME core/density-grids
        COMMAND core_density_grids_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml
            ${PROJECT_SOURCE_DIR}/samples/water.log)

    add_executable(core_surface_text_test tests/core/core_surface_text_test.cpp)
    target_link_libraries(core_surface_text_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_surface_text_test PRIVATE /WX)
    endif()
    add_test(NAME core/surface-text
        COMMAND core_surface_text_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml)

    add_executable(core_contour_test tests/core/core_contour_test.cpp)
    target_link_libraries(core_contour_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_contour_test PRIVATE /WX)
    endif()
    add_test(NAME core/contours COMMAND core_contour_test)
    add_executable(core_surface_mesh_test tests/core/core_surface_mesh_test.cpp)
    target_link_libraries(core_surface_mesh_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_surface_mesh_test PRIVATE /WX)
    endif()
    add_test(NAME core/surface-mesh COMMAND core_surface_mesh_test)
    add_executable(core_scene_styling_test tests/core/core_scene_styling_test.cpp)
    target_link_libraries(core_scene_styling_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_scene_styling_test PRIVATE /WX)
    endif()
    add_test(NAME core/scene-styling
        COMMAND core_scene_styling_test
            ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml
            ${PROJECT_SOURCE_DIR}/samples/water.log)

    add_executable(core_grid_thread_invariance_test tests/core/core_grid_thread_invariance_test.cpp)
    target_link_libraries(core_grid_thread_invariance_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_grid_thread_invariance_test PRIVATE /WX)
    endif()
    add_test(NAME core/grid-thread-invariance
        COMMAND core_grid_thread_invariance_test
            ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml
            ${PROJECT_SOURCE_DIR}/samples/water.log
            ${PROJECT_SOURCE_DIR}/tests/golden/inputs/gamess/exam12.log)

    add_executable(core_worker_threads_test tests/core/core_worker_threads_test.cpp)
    target_link_libraries(core_worker_threads_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_worker_threads_test PRIVATE /WX)
    endif()
    # The thread count is read once per process, so each count is a test.
    foreach(threads 1 64)
        add_test(NAME core/worker-threads-${threads}
            COMMAND core_worker_threads_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml
                ${PROJECT_SOURCE_DIR}/samples/water.log)
        set_tests_properties(core/worker-threads-${threads} PROPERTIES ENVIRONMENT MMP_THREADS=${threads})
    endforeach()

    add_executable(core_orbital_grid_test tests/core/core_orbital_grid_test.cpp)
    target_link_libraries(core_orbital_grid_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_orbital_grid_test PRIVATE /WX)
    endif()
    add_test(NAME core/orbital-grid
        COMMAND core_orbital_grid_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml
            ${PROJECT_SOURCE_DIR}/samples/water.log)

    add_executable(core_bond_sites_test tests/core/core_bond_sites_test.cpp)
    target_link_libraries(core_bond_sites_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_bond_sites_test PRIVATE /WX)
    endif()
    add_test(NAME core/bond-sites
        COMMAND core_bond_sites_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml)

    add_executable(core_string_format_test tests/core/core_string_format_test.cpp)
    target_link_libraries(core_string_format_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_string_format_test PRIVATE /WX)
    endif()
    add_test(NAME core/string-format COMMAND core_string_format_test)

    add_executable(core_line_scan_test tests/core/core_line_scan_test.cpp)
    target_link_libraries(core_line_scan_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_line_scan_test PRIVATE /WX)
    endif()
    add_test(NAME core/line-scan COMMAND core_line_scan_test)

    add_executable(core_log_test tests/core/core_log_test.cpp)
    target_link_libraries(core_log_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_log_test PRIVATE /WX)
    endif()
    add_test(NAME core/log COMMAND core_log_test)
    # The log reads its environment once, so each setting is a run of its own.
    add_test(NAME core/log-env-file
        COMMAND core_log_test env-file ${CMAKE_BINARY_DIR}/core_log_env_file.txt)
    set_tests_properties(core/log-env-file PROPERTIES ENVIRONMENT
        "MMP_LOG=DEBUG;MMP_LOG_FILE=${CMAKE_BINARY_DIR}/core_log_env_file.txt")
    add_test(NAME core/log-env-bad-level
        COMMAND core_log_test env-bad-level ${CMAKE_BINARY_DIR}/core_log_env_level.txt)
    set_tests_properties(core/log-env-bad-level PROPERTIES ENVIRONMENT
        "MMP_LOG=loud;MMP_LOG_FILE=${CMAKE_BINARY_DIR}/core_log_env_level.txt")
    add_test(NAME core/log-env-bad-file
        COMMAND core_log_test env-bad-file ${CMAKE_BINARY_DIR}/core_log_env_stderr.txt)
    set_tests_properties(core/log-env-bad-file PROPERTIES ENVIRONMENT
        "MMP_LOG=;MMP_LOG_FILE=${CMAKE_BINARY_DIR}/no-such-directory/log.txt")

    add_executable(core_bufferfile_test tests/core/core_bufferfile_test.cpp)
    target_link_libraries(core_bufferfile_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_bufferfile_test PRIVATE /WX)
    endif()
    add_test(NAME core/bufferfile
        COMMAND core_bufferfile_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml)

    add_executable(core_text_test tests/core/core_text_test.cpp)
    target_link_libraries(core_text_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_text_test PRIVATE /WX)
    endif()
    add_test(NAME core/text
        COMMAND core_text_test ${PROJECT_SOURCE_DIR}/resources/fonts/DejaVuSans.ttf)

    add_executable(core_picking_test tests/core/core_picking_test.cpp)
    target_link_libraries(core_picking_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_picking_test PRIVATE /WX)
    endif()
    add_test(NAME core/picking
        COMMAND core_picking_test
            ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml
            ${PROJECT_SOURCE_DIR}/samples/water.log
            ${PROJECT_SOURCE_DIR}/tests/golden/inputs/ethanol.pdb)

    add_executable(core_publication_image_test tests/core/core_publication_image_test.cpp)
    target_link_libraries(core_publication_image_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_publication_image_test PRIVATE /WX)
    endif()
    add_test(NAME core/publication-image COMMAND core_publication_image_test)

    add_executable(core_scene_records_test tests/core/core_scene_records_test.cpp)
    target_link_libraries(core_scene_records_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_scene_records_test PRIVATE /WX)
    endif()
    add_test(NAME core/scene-records
        COMMAND core_scene_records_test
            ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml
            ${PROJECT_SOURCE_DIR}/samples/water.log
            ${PROJECT_SOURCE_DIR}/tests/golden/inputs/gamess/exam10.log)

    # CML written and read back, for every golden input.
    add_executable(core_roundtrip_test tests/core/core_roundtrip_test.cpp)
    target_link_libraries(core_roundtrip_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_roundtrip_test PRIVATE /WX)
    endif()
    add_test(NAME core/roundtrip
        COMMAND core_roundtrip_test
            ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml ${PROJECT_SOURCE_DIR})

    # XML entities decoded byte for byte, and the writer's escapes read back.
    add_executable(core_xml_test tests/core/core_xml_test.cpp)
    target_link_libraries(core_xml_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_xml_test PRIVATE /WX)
    endif()
    add_test(NAME core/xml COMMAND core_xml_test)

    # A preferences path that cannot be read is refused, not crashed on.
    add_executable(core_prefs_read_test tests/core/core_prefs_read_test.cpp)
    target_link_libraries(core_prefs_read_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_prefs_read_test PRIVATE /WX)
    endif()
    add_test(NAME core/prefs-read
        COMMAND core_prefs_read_test ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml)

    # Writer output pinned byte for byte: GAMESS deck, $VEC, MOPAC Z-matrix, preferences.
    # Update with: core_writer_test <prefs> <source dir> --update
    add_executable(core_writer_test tests/core/core_writer_test.cpp)
    target_link_libraries(core_writer_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_writer_test PRIVATE /WX)
    endif()
    add_test(NAME core/writers
        COMMAND core_writer_test
            ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml ${PROJECT_SOURCE_DIR})

    # Every option of every GAMESS deck group writer, byte for byte.
    # Update with: core_deck_options_test <prefs> <source dir> --update
    add_executable(core_deck_options_test tests/core/core_deck_options_test.cpp)
    target_link_libraries(core_deck_options_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_deck_options_test PRIVATE /WX)
    endif()
    add_test(NAME core/deck-options
        COMMAND core_deck_options_test
            ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml ${PROJECT_SOURCE_DIR})

    # A failed write (unwritable path, full disk) is reported; so is a damaged $DATA group.
    add_executable(core_write_errors_test tests/core/core_write_errors_test.cpp)
    target_link_libraries(core_write_errors_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_write_errors_test PRIVATE /WX)
    endif()
    add_test(NAME core/write-errors
        COMMAND core_write_errors_test
            ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml ${PROJECT_SOURCE_DIR})

    # Export writers (GAMESS $DATA, energies, frequencies, XYZ, MDL, VRML, POV) byte for byte.
    add_executable(core_export_writers_test tests/core/core_export_writers_test.cpp)
    target_link_libraries(core_export_writers_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_export_writers_test PRIVATE /WX)
    endif()
    add_test(NAME core/export-writers
        COMMAND core_export_writers_test
            ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml ${PROJECT_SOURCE_DIR})

    # InputData copies: same deck byte for byte, deep, every group carried.
    add_executable(core_inputdata_copy_test tests/core/core_inputdata_copy_test.cpp)
    target_link_libraries(core_inputdata_copy_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_inputdata_copy_test PRIVATE /WX)
    endif()
    add_test(NAME core/inputdata-copy
        COMMAND core_inputdata_copy_test
            ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml ${PROJECT_SOURCE_DIR})

    # What the GAMESS input option setters store.
    add_executable(core_deck_defects_test tests/core/core_deck_defects_test.cpp)
    target_link_libraries(core_deck_defects_test PRIVATE macmolplt_core)
    if(MSVC)
        target_compile_options(core_deck_defects_test PRIVATE /WX)
    endif()
    add_test(NAME core/deck-defects COMMAND core_deck_defects_test)

    if(MMP_BUILD_APP)
        # Structure::ReadXML of the builder's structure library: BuilderCML.cpp
        # on its own (wxString, no display), against the core library.
        add_executable(app_structure_xml_test tests/core/app_structure_xml_test.cpp
            src/app/BuilderCML.cpp)
        target_include_directories(app_structure_xml_test PRIVATE
            ${PROJECT_SOURCE_DIR}/src/app ${PROJECT_SOURCE_DIR}/src/render)
        target_include_directories(app_structure_xml_test SYSTEM PRIVATE ${wxWidgets_INCLUDE_DIRS})
        target_compile_definitions(app_structure_xml_test PRIVATE ${wxWidgets_DEFINITIONS})
        target_compile_options(app_structure_xml_test PRIVATE ${wxWidgets_CXX_FLAGS})
        target_link_libraries(app_structure_xml_test PRIVATE macmolplt_core ${wxWidgets_LIBRARIES}
            OpenGL::GL OpenGL::GLU GLEW::GLEW)
        add_test(NAME app/structure-xml COMMAND app_structure_xml_test ${PROJECT_SOURCE_DIR})
    endif()

    find_package(Python3 COMPONENTS Interpreter)
    if(Python3_FOUND)
        file(STRINGS ${PROJECT_SOURCE_DIR}/tests/golden/scene_manifest.txt MMP_SCENE_GOLDEN_LINES)
        foreach(line IN LISTS MMP_SCENE_GOLDEN_LINES)
            string(REGEX REPLACE "#.*" "" line "${line}")
            string(STRIP "${line}" entry)
            if(entry)
                string(REPLACE "|" ";" fields "${entry}")
                list(GET fields 0 input)
                list(GET fields 1 style)
                list(GET fields 2 name)
                add_test(NAME scene/${name}
                    COMMAND Python3::Interpreter
                        ${PROJECT_SOURCE_DIR}/tests/golden/run_scene_goldens.py
                        --exe $<TARGET_FILE:scene_dump>
                        --prefs ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml
                        --check
                        ${input}
                        ${style}
                        ${name})
            endif()
        endforeach()
    endif()
    # Fragmenter goldens: the core against references made by metalquicha's
    # Fortran fragmenter.
    if(Python3_FOUND)
        file(STRINGS ${PROJECT_SOURCE_DIR}/tests/golden/fragmenter_manifest.txt
            MMP_FRAGMENTER_LINES)
        foreach(line IN LISTS MMP_FRAGMENTER_LINES)
            string(REGEX REPLACE "#.*" "" line "${line}")
            string(STRIP "${line}" entry)
            if(entry)
                string(REPLACE "|" ";" fields "${entry}")
                list(GET fields 2 name)
                string(STRIP "${name}" name)
                add_test(NAME fragmenter/${name}
                    COMMAND Python3::Interpreter
                        ${PROJECT_SOURCE_DIR}/tests/golden/run_fragmenter_goldens.py
                        --exe $<TARGET_FILE:fragment_dump> ${name})
            endif()
        endforeach()
    endif()
    # Data goldens: core_dump needs no display and runs in the core-only build.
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
                        --core-dump $<TARGET_FILE:core_dump>
                        --prefs ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml
                        ${input})
            endif()
        endforeach()
    else()
        message(STATUS "Python 3 not found; golden tests disabled")
    endif()
    if(NOT MMP_BUILD_APP)
        message(STATUS "App not built; render and application golden tests disabled")
    elseif(Python3_FOUND)
        # The same inputs through the app's --golden-dump (MolDisplayWin::OpenFile)
        # against the same references: checks the app reads what the core reads.
        foreach(line IN LISTS MMP_GOLDEN_LINES)
            string(REGEX REPLACE "#.*" "" line "${line}")
            string(STRIP "${line}" input)
            if(input)
                get_filename_component(name "${input}" NAME)
                add_test(NAME golden-app/${name}
                    COMMAND Python3::Interpreter
                        ${PROJECT_SOURCE_DIR}/tests/golden/run_goldens.py
                        --app $<TARGET_FILE:wxmacmolplt> ${input})
            endif()
        endforeach()
        file(STRINGS ${PROJECT_SOURCE_DIR}/tests/golden/render_manifest.txt MMP_RENDER_GOLDEN_LINES)
        foreach(line IN LISTS MMP_RENDER_GOLDEN_LINES)
            string(REGEX REPLACE "#.*" "" line "${line}")
            string(STRIP "${line}" entry)
            if(entry)
                string(REPLACE "|" ";" fields "${entry}")
                list(GET fields 0 input)
                list(GET fields 1 style)
                list(GET fields 2 name)
                add_test(NAME render/${name}
                    COMMAND Python3::Interpreter
                        ${PROJECT_SOURCE_DIR}/tests/golden/run_render_goldens.py
                        --app $<TARGET_FILE:wxmacmolplt>
                        --check
                        ${input}
                        ${style}
                        ${name})
            endif()
        endforeach()
        file(STRINGS ${PROJECT_SOURCE_DIR}/tests/golden/publication_manifest.txt
            MMP_PUBLICATION_LINES)
        foreach(line IN LISTS MMP_PUBLICATION_LINES)
            string(REGEX REPLACE "#.*" "" line "${line}")
            string(STRIP "${line}" entry)
            if(entry)
                string(REPLACE "|" ";" fields "${entry}")
                list(GET fields 0 input)
                list(GET fields 1 style)
                list(GET fields 2 name)
                add_test(NAME publication/${name}
                    COMMAND Python3::Interpreter
                        ${PROJECT_SOURCE_DIR}/tests/golden/run_render_goldens.py
                        --app $<TARGET_FILE:wxmacmolplt> --publication
                        --check ${input} ${style} ${name})
            endif()
        endforeach()
        if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
            # --render-image must not depend on the system appearance: the same
            # image, drawn under a dark GTK theme, matches the reference
            # (MolDisplayWin::DoPrefDependent turns a white background black in
            # dark mode unless gRenderImageMode is set).
            add_test(NAME render/dark-mode-water-default
                COMMAND Python3::Interpreter
                    ${PROJECT_SOURCE_DIR}/tests/golden/run_render_goldens.py
                    --app $<TARGET_FILE:wxmacmolplt>
                    --check
                    samples/water.log default water-default)
            set_tests_properties(render/dark-mode-water-default PROPERTIES
                ENVIRONMENT "GTK_THEME=Adwaita:dark")
        endif()
        # Every app test connects to the one X display the suite runs on (the
        # outer xvfb-run). Under ctest -j a burst of simultaneous connections
        # makes Xvfb drop some (XOpenDisplay fails with ECONNRESET or EAGAIN,
        # GTK does not start and the test exits 255). The lock runs one app
        # test at a time; tests that need no display still run in parallel.
        get_directory_property(MMP_ALL_TESTS TESTS)
        foreach(test IN LISTS MMP_ALL_TESTS)
            if(test MATCHES "^(golden-app|publication|render)/")
                set_tests_properties(${test} PROPERTIES RESOURCE_LOCK mmp_display)
            endif()
        endforeach()
    endif()
endif()

# Every executable above is first-party code.
get_property(MMP_TEST_TARGETS DIRECTORY PROPERTY BUILDSYSTEM_TARGETS)
foreach(target IN LISTS MMP_TEST_TARGETS)
    get_target_property(type ${target} TYPE)
    if(type STREQUAL "EXECUTABLE")
        mmp_enable_warnings(${target})
    endif()
endforeach()

# --- Python bindings --------------------------------------------------------

option(MMP_BUILD_PYTHON "Build the Python module (needs Python and nanobind)" OFF)
if(MMP_BUILD_PYTHON)
    add_subdirectory(python)
endif()

# --- Summary ----------------------------------------------------------------

message(STATUS "")
message(STATUS "wxMacMolPlt ${PROJECT_VERSION}")
message(STATUS "  Build type:    ${CMAKE_BUILD_TYPE}")
if(MMP_BUILD_APP)
    message(STATUS "  App:           yes (wxWidgets ${wxWidgets_VERSION_STRING})")
else()
    message(STATUS "  App:           no (core library only)")
endif()
message(STATUS "  Python module: ${MMP_BUILD_PYTHON}")
message(STATUS "")
