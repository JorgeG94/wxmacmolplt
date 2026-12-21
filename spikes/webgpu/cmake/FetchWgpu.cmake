# Downloads the pinned wgpu-native release into the build tree and defines the
# imported target wgpu::native. Nothing is committed: the zip is fetched at
# configure time and verified against the SHA-256 below.
set(WGPU_NATIVE_TAG "v29.0.0.0")

if(APPLE)
  if(CMAKE_SYSTEM_PROCESSOR MATCHES "arm64|aarch64" OR CMAKE_OSX_ARCHITECTURES MATCHES "arm64")
    set(_wgpu_plat "macos-aarch64")
    set(_wgpu_sha "e3e3f6144f9b197b8199681e956391631cfc6d1cef057a1e8c5a1c6aedef5054")
  else()
    set(_wgpu_plat "macos-x86_64")
    set(_wgpu_sha "8201b3b9c05c395b9d3c8bb37d965c0c47c5e53a2e251cf6af04356f01e6c81a")
  endif()
  set(_wgpu_lib "libwgpu_native.dylib")
elseif(UNIX)
  if(CMAKE_SYSTEM_PROCESSOR MATCHES "aarch64|arm64")
    set(_wgpu_plat "linux-aarch64")
    set(_wgpu_sha "d763c855a15ab77d43638769514e4cb24b2ab025928160ffbd8b791b1d5a083f")
  else()
    set(_wgpu_plat "linux-x86_64")
    set(_wgpu_sha "cf614af80f23c6364a13f6569e7ae4ca7367ebf6062e3d3d6e80e205264636b4")
  endif()
  set(_wgpu_lib "libwgpu_native.so")
else()
  message(FATAL_ERROR "wgpu-native spike: unsupported platform")
endif()

set(_wgpu_dir "${CMAKE_BINARY_DIR}/wgpu-native-${WGPU_NATIVE_TAG}-${_wgpu_plat}")
set(_wgpu_zip "${CMAKE_BINARY_DIR}/wgpu-${_wgpu_plat}-release-${WGPU_NATIVE_TAG}.zip")
if(NOT EXISTS "${_wgpu_dir}/lib/${_wgpu_lib}")
  set(_wgpu_url "https://github.com/gfx-rs/wgpu-native/releases/download/${WGPU_NATIVE_TAG}/wgpu-${_wgpu_plat}-release.zip")
  message(STATUS "Downloading ${_wgpu_url}")
  file(DOWNLOAD "${_wgpu_url}" "${_wgpu_zip}" EXPECTED_HASH SHA256=${_wgpu_sha} SHOW_PROGRESS)
  file(MAKE_DIRECTORY "${_wgpu_dir}")
  file(ARCHIVE_EXTRACT INPUT "${_wgpu_zip}" DESTINATION "${_wgpu_dir}")
endif()

add_library(wgpu::native SHARED IMPORTED)
set_target_properties(wgpu::native PROPERTIES
  IMPORTED_LOCATION "${_wgpu_dir}/lib/${_wgpu_lib}"
  IMPORTED_NO_SONAME TRUE
  INTERFACE_INCLUDE_DIRECTORIES "${_wgpu_dir}/include")
