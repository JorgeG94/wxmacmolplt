set(MMP_SOURCES
    aboutwxmacmolplt.cpp
    appendframesoptions.cpp
    AtomTypeList.cpp
    BasisSet.cpp
    BFiles.cpp
    bondsdlg.cpp
    build_palette.cpp
    changeatomorderdialog.cpp
    ChooseDialog.cpp
    choosevecgroup.cpp
    CML.cpp
    colorArea.cpp
    coordinateoffset.cpp
    coordinateswindow.cpp
    DataClasses.cpp
    energyplotdialog.cpp
    exportoptionsdialog.cpp
    Files.cpp
    FloatSlider.cpp
    fmofragmentationdialog.cpp
    Frame.cpp
    frameenergy.cpp
    frequenciesdialog.cpp
    GaussHermite.cpp
    Geometries.cpp
    glf.cpp
    GoldenDump.cpp
    GLRenderCache.cpp
    Gradient.cpp
    inputbuilder.cpp
    InputData.cpp
    inputfileeditor.cpp
    InputWizard.cpp
    Internals.cpp
    llmdialog.cpp
    main.cpp
    Math3D.cpp
    MEP.cpp
    MMPPrefs.cpp
    MolDisplayWin.cpp
    MoleculeData.cpp
    mpGLCanvas.cpp
    myPrefs.cpp
    MyTypes.cpp
    OpenGLGraphics.cpp
    orbitals.cpp
    preview_canvas.cpp
    printoptions.cpp
    Progress.cpp
    qtexport.cpp
    RysPolynomial.cpp
    selectfiletype.cpp
    setbondlength.cpp
    setPreference.cpp
    setscreenplane.cpp
    SurfaceBase.cpp
    surfaceDlg.cpp
    surfaceswindow.cpp
    SurfWin.cpp
    swfexport.cpp
    swfexport-g.cpp
    symmetrypointgroupdlg.cpp
    VirtualSphere.cpp
    windowparameters.cpp
    wxFiles.cpp
    wxMolGraph.cpp
    wxUglyChoice.cpp
    XML.cpp
    zmatrixcalculator.cpp
)

if(NOT MMP_SYSTEM_GLEW)
    list(APPEND MMP_SOURCES glew.cpp)
endif()

# Runtime data loaded via wxStandardPaths::GetResourcesDir(). The code expects
# every file flat in that directory (no fonts/ or shaders/ subfolders).
set(MMP_RESOURCES
    ${PROJECT_SOURCE_DIR}/resources/MacMolPlt.Prefs.xml
    ${PROJECT_SOURCE_DIR}/resources/fonts/arial1.bmf
    ${PROJECT_SOURCE_DIR}/resources/fonts/arial1.glf
    ${PROJECT_SOURCE_DIR}/resources/fonts/BsVeraSans.fdb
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
        ${MMP_SOURCES} ${MMP_RESOURCES} ${MMP_MAC_ICONS})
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

target_include_directories(wxmacmolplt PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_definitions(wxmacmolplt PRIVATE
    ${wxWidgets_DEFINITIONS}
    $<$<CONFIG:Debug>:${wxWidgets_DEFINITIONS_DEBUG}>
    $<$<BOOL:${MMP_SYSTEM_GLEW}>:SYSTEM_GLEW>
    INSTALL_PREFIX="${CMAKE_INSTALL_PREFIX}"
    # Apple deprecated OpenGL; the renderer still relies on it.
    $<$<PLATFORM_ID:Darwin>:GL_SILENCE_DEPRECATION>)
target_include_directories(wxmacmolplt SYSTEM PRIVATE ${wxWidgets_INCLUDE_DIRS})
target_compile_options(wxmacmolplt PRIVATE ${wxWidgets_CXX_FLAGS})
target_link_libraries(wxmacmolplt PRIVATE
    ${wxWidgets_LIBRARIES} OpenGL::GL OpenGL::GLU
    $<$<BOOL:${MMP_SYSTEM_GLEW}>:GLEW::GLEW>)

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
