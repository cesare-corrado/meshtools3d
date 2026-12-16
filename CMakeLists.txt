# meshtools3d: needs CGAL 6 (header-only, with its ImageIO component), Boost
# (headers) and a C++17 compiler. TBB is optional: if it is found, the code is
# linked with it (parallel meshing and Laplace solver).
cmake_minimum_required(VERSION 3.22)

project( meshtools3d CXX )

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

# CGAL and its components
find_package( CGAL 6.0 REQUIRED COMPONENTS ImageIO )

# TBB (optional); CGAL_TBB_support defines the target CGAL::TBB_support
find_package( TBB QUIET )
include( CGAL_TBB_support )

# Project version: the VERSION file is the single source of truth.
# It is passed to the code as the M3D_VERSION macro (meshtools3d --version).
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/VERSION" M3D_VERSION LIMIT_COUNT 1)
message(STATUS "meshtools3d version: ${M3D_VERSION}")

add_subdirectory(m3d/src)

add_executable(meshtools3d applications/main.cpp)
target_compile_definitions(meshtools3d PRIVATE M3D_VERSION="${M3D_VERSION}")
target_link_libraries(meshtools3d PRIVATE m3d)

# MSVC: CGAL needs /bigobj; NOMINMAX keeps windows.h from defining min and max
if(MSVC)
  target_compile_options(m3d PUBLIC /bigobj /permissive-)
  target_compile_definitions(m3d PUBLIC NOMINMAX _USE_MATH_DEFINES)
endif()
