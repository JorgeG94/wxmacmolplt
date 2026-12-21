# Stage 7 spike: wxWidgets window + wgpu-native impostor spheres.
# Standalone: not part of the top-level build.
#   cmake -S spikes/webgpu -B build-webgpu && cmake --build build-webgpu
cmake_minimum_required(VERSION 3.21)
project(mmp_webgpu_spike CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE RelWithDebInfo)
endif()

include(cmake/FetchWgpu.cmake)
find_package(wxWidgets 3.2 REQUIRED COMPONENTS core base)
include(${wxWidgets_USE_FILE})

set(SRC src/main.cpp src/SphereRenderer.cpp src/Png.cpp)
if(APPLE)
  enable_language(OBJCXX)
  list(APPEND SRC src/Surface_mac.mm)
else()
  find_package(PkgConfig REQUIRED)
  pkg_check_modules(GTK3 REQUIRED IMPORTED_TARGET gtk+-3.0)
  list(APPEND SRC src/Surface_gtk.cpp)
  pkg_check_modules(WAYLAND IMPORTED_TARGET wayland-client)
endif()

add_executable(wgpu_spike ${SRC})
target_compile_options(wgpu_spike PRIVATE -Wall -Wextra)
target_link_libraries(wgpu_spike PRIVATE wgpu::native ${wxWidgets_LIBRARIES})
if(APPLE)
  target_link_libraries(wgpu_spike PRIVATE "-framework QuartzCore" "-framework Metal" "-framework AppKit")
else()
  target_link_libraries(wgpu_spike PRIVATE PkgConfig::GTK3)
  if(WAYLAND_FOUND)
    target_compile_definitions(wgpu_spike PRIVATE MMP_SPIKE_WAYLAND)
    target_link_libraries(wgpu_spike PRIVATE PkgConfig::WAYLAND)
  endif()
endif()
# Run from the build tree: point the rpath at the imported library's directory.
get_target_property(_wgpu_loc wgpu::native IMPORTED_LOCATION)
get_filename_component(_wgpu_libdir "${_wgpu_loc}" DIRECTORY)
set_target_properties(wgpu_spike PROPERTIES BUILD_RPATH "${_wgpu_libdir}")
