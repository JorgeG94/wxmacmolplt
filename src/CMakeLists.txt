# --- Core library -----------------------------------------------------------
#
# libmacmolplt: the molecule model, file readers, basis sets, orbitals and
# surface grids, and the GAMESS input model. Plain C++17: it must not use
# the app, the renderer or wxWidgets, none of which is on its include path.

add_library(macmolplt_core STATIC
    core/api/MacMolPlt.cpp
    core/fragmenter/Fragmenter.cpp
    core/fragmenter/FragmenterBonds.cpp
    core/fragmenter/FragmenterChemistry.cpp
    core/fragmenter/FragmenterElements.cpp
    core/fragmenter/FragmenterGraph.cpp
    core/fragmenter/FragmenterPartition.cpp
    core/fragmenter/FragmenterRepair.cpp
    core/fragmenter/FragmenterSpatial.cpp
    core/fragmenter/FrameFragmenter.cpp
    core/model/BondSites.cpp
    core/model/Camera.cpp
    core/model/AtomTypeList.cpp
    core/model/EnergyMinimizer.cpp
    core/model/Fragmentation.cpp
    core/model/Frame.cpp
    core/model/FrameOrbitals.cpp
    core/model/FrameVibrations.cpp
    core/model/Geometries.cpp
    core/model/GeometryCleanup.cpp
    core/model/GoldenDump.cpp
    core/model/Gradient.cpp
    core/model/HessianModes.cpp
    core/model/Internals.cpp
    core/model/MMPPrefs.cpp
    core/model/Scene.cpp
    core/model/ScenePicker.cpp
    core/model/SceneSurfaceGeometry.cpp
    core/model/Spectrum.cpp
    core/model/Math3D.cpp
    core/model/Log.cpp
    core/model/Messages.cpp
    core/model/MoleculeData.cpp
    core/model/MyTypes.cpp
    core/model/Progress.cpp
    core/model/PublicationImage.cpp
    core/model/ReactionPath.cpp
    core/model/TransitionStateCheck.cpp
    core/model/UffParameters.cpp
    core/model/UffTyping.cpp
    core/model/UniversalForceField.cpp
    core/model/VirtualSphere.cpp
    core/model/ZMatrix.cpp
    core/model/WorkerThread.cpp
    core/quantum/BasisSet.cpp
    core/quantum/DataClasses.cpp
    core/quantum/GaussHermite.cpp
    core/quantum/MEP.cpp
    core/quantum/RysPolynomial.cpp
    core/quantum/OrbitalLevels.cpp
    core/quantum/QuasiAtomicOrbitals.cpp
    core/quantum/SphericalToCartesian.cpp
    core/quantum/SurfaceBase.cpp
    core/quantum/SurfaceUpdate.cpp
    core/quantum/MOAmplitude.cpp
    core/quantum/Orb2DSurface.cpp
    core/quantum/Orb3DSurface.cpp
    core/quantum/OrbitalRec.cpp
    core/quantum/orbitals.cpp
    core/quantum/TEDensity3DSurface.cpp
    core/text/GlyphAtlas.cpp
    core/text/TextLayout.cpp
    core/text/TrueTypeFont.cpp
    core/io/BFiles.cpp
    core/io/CMLNames.cpp
    core/io/CMLRead.cpp
    core/io/CMLReadData.cpp
    core/io/CMLWrite.cpp
    core/io/Files.cpp
    core/io/StringFormat.cpp
    core/io/DamagedFile.cpp
    core/io/LineScan.cpp
    core/io/InputData.cpp
    core/io/InputDataRead.cpp
    core/io/InputDeckWriter.cpp
    core/io/InputGroupsControl.cpp
    core/io/InputGroupsDataGuess.cpp
    core/io/InputGroupsDFTFragments.cpp
    core/io/InputGroupsSolver.cpp
    core/io/InputGroupsSystemBasis.cpp
    core/io/ProgramRunPlan.cpp
    core/io/writers/ExportText.cpp
    core/io/writers/ExportVRML.cpp
    core/io/writers/MqcFragmentInput.cpp
    core/io/writers/MqcInputWriter.cpp
    core/io/writers/ProgramInput.cpp
    core/io/writers/TercoInputWriter.cpp
    core/io/readers/GamessInputReader.cpp
    core/io/readers/GamessLogHelpers.cpp
    core/io/readers/GamessLogReader.cpp
    core/io/readers/GamessTrajectoryReader.cpp
    core/io/readers/MDLReader.cpp
    core/io/readers/MoldenReader.cpp
    core/io/readers/MolekelReader.cpp
    core/io/readers/MolPltReader.cpp
    core/io/readers/JsonValues.cpp
    core/io/readers/MqcReader.cpp
    core/io/readers/MopacReader.cpp
    core/io/readers/PDBReader.cpp
    core/io/readers/ProgramData.cpp
    core/io/readers/ProgramReader.cpp
    core/io/readers/TercoReader.cpp
    core/io/readers/XYZReader.cpp
    core/io/ReaderUtil.cpp
    core/io/XML.cpp
)
set_target_properties(macmolplt_core PROPERTIES OUTPUT_NAME macmolplt)
target_include_directories(macmolplt_core PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/core/api
    ${CMAKE_CURRENT_SOURCE_DIR}/core/model
    ${CMAKE_CURRENT_SOURCE_DIR}/core/quantum
    ${CMAKE_CURRENT_SOURCE_DIR}/core/io
    ${CMAKE_CURRENT_SOURCE_DIR}/core/text
    ${CMAKE_CURRENT_SOURCE_DIR}/core/fragmenter)
# stb_truetype is used by core/text/TrueTypeFont.cpp only, nlohmann/json and toml++ by
# the metalquicha and terco readers.
target_include_directories(macmolplt_core SYSTEM PRIVATE
    ${PROJECT_SOURCE_DIR}/third_party/stb
    ${PROJECT_SOURCE_DIR}/third_party
    ${PROJECT_SOURCE_DIR}/third_party/tomlplusplus)
find_package(Threads REQUIRED)
target_link_libraries(macmolplt_core PUBLIC Threads::Threads)

mmp_enable_warnings(macmolplt_core)

# The fragmenter breaks ties on the last bit of a distance, so a compiler that
# fuses multiply and add could fragment a symmetric structure differently. The
# same structure must give the same fragments on every machine. MSVC's default,
# /fp:precise, does not fuse.
if(NOT MSVC)
    get_target_property(MMP_FRAGMENTER_SOURCES macmolplt_core SOURCES)
    list(FILTER MMP_FRAGMENTER_SOURCES INCLUDE REGEX "^core/fragmenter/")
    set_property(SOURCE ${MMP_FRAGMENTER_SOURCES}
        APPEND PROPERTY COMPILE_OPTIONS -ffp-contract=off)
endif()

# MSVC only: GCC and Clang get -Werror on every target (MMP_WARNINGS_AS_ERRORS).
option(MMP_WERROR_CHANGED_FILES "MSVC: treat warnings in the listed files as errors" ON)
if(MMP_WERROR_CHANGED_FILES)
    if(MSVC)
        set(MMP_WERROR_OPTION /WX)
    endif()
    if(MMP_WERROR_OPTION)
        set_source_files_properties(core/model/BondSites.cpp core/model/Scene.cpp
            core/fragmenter/Fragmenter.cpp
            core/fragmenter/FragmenterBonds.cpp
            core/fragmenter/FragmenterChemistry.cpp
            core/fragmenter/FragmenterElements.cpp
            core/fragmenter/FragmenterGraph.cpp
            core/fragmenter/FragmenterPartition.cpp
            core/fragmenter/FragmenterRepair.cpp
            core/fragmenter/FragmenterSpatial.cpp
            core/fragmenter/FrameFragmenter.cpp
            core/model/EnergyMinimizer.cpp
            core/model/Fragmentation.cpp
            core/model/HessianModes.cpp
            core/model/Spectrum.cpp
            core/model/UffParameters.cpp
            core/model/UffTyping.cpp
            core/model/UniversalForceField.cpp
            core/io/readers/JsonValues.cpp
            core/io/readers/MqcReader.cpp
            core/io/readers/ProgramData.cpp
            core/io/readers/ProgramReader.cpp
            core/io/readers/TercoReader.cpp
            core/model/GeometryCleanup.cpp
            core/model/ReactionPath.cpp
            core/model/TransitionStateCheck.cpp
            core/model/ZMatrix.cpp
            core/model/GoldenDump.cpp
            core/model/Log.cpp
            core/model/PublicationImage.cpp
            core/model/ScenePicker.cpp
            core/model/SceneSurfaceGeometry.cpp
            core/text/GlyphAtlas.cpp
            core/text/TextLayout.cpp
            core/io/DamagedFile.cpp
            core/io/LineScan.cpp
            core/io/StringFormat.cpp
            core/io/ProgramRunPlan.cpp
            core/io/writers/ExportText.cpp
            core/io/writers/ExportVRML.cpp
            core/io/writers/MqcFragmentInput.cpp
            core/io/writers/MqcInputWriter.cpp
            core/io/writers/ProgramInput.cpp
            core/io/writers/TercoInputWriter.cpp
            core/io/InputGroupsControl.cpp
            core/io/InputGroupsDataGuess.cpp
            core/io/InputGroupsDFTFragments.cpp
            core/io/InputGroupsSolver.cpp
            core/io/InputGroupsSystemBasis.cpp
            core/io/readers/GamessLogReader.cpp
            core/io/readers/GamessTrajectoryReader.cpp
            core/io/XML.cpp
            core/io/InputDeckWriter.cpp
            core/io/BFiles.cpp
            core/model/MoleculeData.cpp
            core/model/FrameVibrations.cpp
            core/io/InputData.cpp
            core/io/InputDataRead.cpp
            core/model/Geometries.cpp
            core/model/VirtualSphere.cpp
            core/quantum/MEP.cpp
            core/model/MMPPrefs.cpp
            core/io/CMLNames.cpp
            core/quantum/BasisSet.cpp
            core/quantum/DataClasses.cpp
            core/quantum/OrbitalLevels.cpp
            core/quantum/QuasiAtomicOrbitals.cpp
            core/quantum/SphericalToCartesian.cpp
            core/quantum/SurfaceBase.cpp
            core/quantum/Orb2DSurface.cpp
            core/quantum/SurfaceUpdate.cpp
            render/GLPreviewRenderer.cpp
            render/GLRenderBackend.cpp
            PROPERTIES COMPILE_OPTIONS "${MMP_WERROR_OPTION}")
    endif()
endif()

if(NOT MMP_BUILD_APP)
    return()
endif()

# --- Application ------------------------------------------------------------
#
# The wxWidgets GUI (app/) and the OpenGL renderer (render/). The renderer is
# built into the app because it is implemented as MolDisplayWin methods.

set(MMP_SOURCES
    app/ChooseDialog.cpp
    app/FileExport.cpp
    app/FloatSlider.cpp
    app/InputWizard.cpp
    app/MolDisplayWin.cpp
    app/ProgressDialog.cpp
    app/PublicationImageDialog.cpp
    app/aboutwxmacmolplt.cpp
    app/appendframesoptions.cpp
    app/bondsdlg.cpp
    app/BuilderCML.cpp
    app/build_palette.cpp
    app/changeatomorderdialog.cpp
    app/choosevecgroup.cpp
    app/colorArea.cpp
    app/coordinateoffset.cpp
    app/coordinateswindow.cpp
    app/energyplotdialog.cpp
    app/exportoptionsdialog.cpp
    app/fmofragmentationdialog.cpp
    app/frameenergy.cpp
    app/frequenciesdialog.cpp
    app/inputbuilder.cpp
    app/inputbuilderframe.cpp
    app/inputfileeditor.cpp
    app/llmdialog.cpp
    app/main.cpp
    app/mpGLCanvas.cpp
    app/myPrefs.cpp
    app/preview_canvas.cpp
    app/printoptions.cpp
    app/programinputdialog.cpp
    app/programpaths.cpp
    app/programrunner.cpp
    app/selectfiletype.cpp
    app/setPreference.cpp
    app/setbondlength.cpp
    app/setscreenplane.cpp
    app/spectradialog.cpp
    app/fragmentsdialog.cpp
    app/orbitalsdialog.cpp
    app/surfaceDlg.cpp
    app/surfaceswindow.cpp
    app/confirmtransitiondialog.cpp
    app/transitionstatedialog.cpp
    app/workflowcontrols.cpp
    app/symmetrypointgroupdlg.cpp
    app/windowparameters.cpp
    app/WindowProjection.cpp
    app/wxFiles.cpp
    app/wxMolGraph.cpp
    app/wxUglyChoice.cpp
    app/zmatrixcalculator.cpp
    app/zmatrixdialog.cpp
    render/GLPreviewRenderer.cpp
    render/GLRenderCache.cpp
    render/GLTextRenderer.cpp
    render/GLRenderBackend.cpp
)

# Runtime data loaded via wxStandardPaths::GetResourcesDir(). The code expects
# every file flat in that directory (no fonts/ or shaders/ subfolders).
set(MMP_RESOURCES
    ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml
    ${PROJECT_SOURCE_DIR}/resources/fonts/DejaVuSans.ttf
    ${PROJECT_SOURCE_DIR}/resources/organics.cml
    ${PROJECT_SOURCE_DIR}/resources/solvents.cml
    ${PROJECT_SOURCE_DIR}/resources/amino_acids.cml
    ${PROJECT_SOURCE_DIR}/resources/shaders/perpixel_dirlight_v.glsl
    ${PROJECT_SOURCE_DIR}/resources/shaders/perpixel_dirlight_f.glsl
    ${PROJECT_SOURCE_DIR}/resources/shaders/shadows_v.glsl
    ${PROJECT_SOURCE_DIR}/resources/shaders/shadows_f.glsl
    ${PROJECT_SOURCE_DIR}/resources/splash.jpg
    ${PROJECT_SOURCE_DIR}/resources/view.png
)

if(APPLE)
    set(MMP_MAC_ICONS
        ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.icns
        ${PROJECT_SOURCE_DIR}/resources/bindoc.icns
        ${PROJECT_SOURCE_DIR}/resources/prefs.icns
        ${PROJECT_SOURCE_DIR}/resources/text-doc.icns
    )
    set_source_files_properties(${MMP_RESOURCES} ${MMP_MAC_ICONS}
        PROPERTIES MACOSX_PACKAGE_LOCATION Resources)
    add_executable(wxmacmolplt MACOSX_BUNDLE
        ${MMP_SOURCES} app/MacHeadless.mm ${MMP_RESOURCES} ${MMP_MAC_ICONS})
    set_target_properties(wxmacmolplt PROPERTIES
        OUTPUT_NAME "wxMacMolPlt"
        MACOSX_BUNDLE_INFO_PLIST ${PROJECT_SOURCE_DIR}/cmake/Info.plist.in
        MACOSX_BUNDLE_GUI_IDENTIFIER "gov.ameslab.wxMacMolplt"
        MACOSX_BUNDLE_BUNDLE_VERSION ${PROJECT_VERSION}
        MACOSX_BUNDLE_SHORT_VERSION_STRING ${PROJECT_VERSION})
elseif(WIN32)
    add_executable(wxmacmolplt WIN32 ${MMP_SOURCES}
        ${PROJECT_SOURCE_DIR}/wxMacMolPlt.rc)
else()
    add_executable(wxmacmolplt ${MMP_SOURCES})
    # Mirror the install layout in the build tree (bin/ and share/wxmacmolplt/)
    # so the app finds its resources when run from the build directory: wx
    # locates them relative to the executable's bin/ directory.
    set_target_properties(wxmacmolplt PROPERTIES
        RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
    add_custom_command(TARGET wxmacmolplt POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E make_directory ${CMAKE_BINARY_DIR}/share/wxmacmolplt
        COMMAND ${CMAKE_COMMAND} -E copy_if_different ${MMP_RESOURCES}
            ${CMAKE_BINARY_DIR}/share/wxmacmolplt
        COMMENT "Staging resources in the build tree")
endif()

target_include_directories(wxmacmolplt PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/app
    ${CMAKE_CURRENT_SOURCE_DIR}/render)
target_compile_definitions(wxmacmolplt PRIVATE
    ${wxWidgets_DEFINITIONS}
    $<$<CONFIG:Debug>:${wxWidgets_DEFINITIONS_DEBUG}>
    INSTALL_PREFIX="${CMAKE_INSTALL_PREFIX}"
    # Apple deprecated OpenGL; the renderer still relies on it.
    $<$<PLATFORM_ID:Darwin>:GL_SILENCE_DEPRECATION>)
target_include_directories(wxmacmolplt SYSTEM PRIVATE ${wxWidgets_INCLUDE_DIRS})
target_compile_options(wxmacmolplt PRIVATE ${wxWidgets_CXX_FLAGS})
if(MMP_WERROR_CHANGED_FILES)
    if(MMP_WERROR_OPTION)
        set_source_files_properties(
            core/model/Camera.cpp
            app/main.cpp
            app/fragmentsdialog.cpp
            app/orbitalsdialog.cpp
            app/fragmentsdialog.h
            app/orbitalsdialog.h
            app/confirmtransitiondialog.cpp
            app/confirmtransitiondialog.h
            app/transitionstatedialog.cpp
            app/transitionstatedialog.h
            app/workflowcontrols.cpp
            app/workflowcontrols.h
            app/zmatrixdialog.cpp
            app/zmatrixdialog.h
            app/main.h
            app/MolDisplayWin.cpp
            app/MolDisplayWin.h
            app/mpGLCanvas.cpp
            app/mpGLCanvas.h
            app/inputbuilderframe.cpp
            app/inputbuilderframe.h
            app/programinputdialog.cpp
            app/programinputdialog.h
            app/PublicationImageDialog.cpp
            app/PublicationImageDialog.h
            app/programpaths.cpp
            app/programpaths.h
            app/programrunner.cpp
            app/programrunner.h
            app/WindowProjection.cpp
            render/GLTextRenderer.cpp
            PROPERTIES COMPILE_OPTIONS "${MMP_WERROR_OPTION}")
    endif()
endif()
mmp_enable_warnings(wxmacmolplt)
target_link_libraries(wxmacmolplt PRIVATE
    macmolplt_core ${wxWidgets_LIBRARIES} OpenGL::GL OpenGL::GLU GLEW::GLEW)

# --- Install ----------------------------------------------------------------

include(GNUInstallDirs)
if(APPLE)
    install(TARGETS wxmacmolplt BUNDLE DESTINATION .)
elseif(WIN32)
    install(TARGETS wxmacmolplt RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
    install(FILES ${MMP_RESOURCES} DESTINATION ${CMAKE_INSTALL_BINDIR})
else()
    install(TARGETS wxmacmolplt RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
    install(FILES ${MMP_RESOURCES}
        DESTINATION ${CMAKE_INSTALL_DATADIR}/wxmacmolplt)
    install(FILES ${PROJECT_SOURCE_DIR}/resources/wxmacmolplt.1
        DESTINATION ${CMAKE_INSTALL_MANDIR}/man1)
    install(FILES ${PROJECT_SOURCE_DIR}/resources/wxmacmolplt.desktop
        DESTINATION ${CMAKE_INSTALL_DATADIR}/applications)
    install(FILES ${PROJECT_SOURCE_DIR}/resources/wxmacmolplt.png
        DESTINATION ${CMAKE_INSTALL_DATADIR}/pixmaps)
endif()
