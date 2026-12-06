cmake_minimum_required(VERSION 3.20)

project(LevinLib
  VERSION 0.1.0
  DESCRIPTION "Quadric surface intersection library based on Levin's method"
  LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

include(FetchContent)

set(BUILD_TESTING OFF CACHE BOOL "" FORCE)
set(EIGEN_BUILD_DOC OFF CACHE BOOL "" FORCE)
set(EIGEN_BUILD_TESTING OFF CACHE BOOL "" FORCE)
set(EIGEN_BUILD_PKGCONFIG OFF CACHE BOOL "" FORCE)
FetchContent_Declare(
  eigen
  GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
  GIT_TAG 3.4.0
  GIT_SHALLOW TRUE
  SYSTEM
  EXCLUDE_FROM_ALL)
FetchContent_MakeAvailable(eigen)

set(LEVIN_PUBLIC_HEADERS
  src/Include/levin_curves.h
  src/Include/levin_intersector.h
  src/Include/levin_nurbs.h
  src/Include/levin_serialization.h
  src/Include/levin_surfaces.h
  src/Include/levin_types.h)

set(LEVIN_INTERNAL_HEADERS
  src/Internal/levin_double_double.h
  src/Internal/levin_internal.h
  src/Internal/levin_sampling.h)

add_library(levin STATIC
  src/Source/levin_inertia.cpp
  src/Source/levin_intersector.cpp
  src/Source/levin_math.cpp
  src/Source/levin_nurbs.cpp
  src/Source/levin_recognize.cpp
  src/Source/levin_sampling.cpp
  src/Source/levin_serialization.cpp
  src/Source/levin_trimming.cpp
  ${LEVIN_PUBLIC_HEADERS}
  ${LEVIN_INTERNAL_HEADERS})
add_library(LevinLib::levin ALIAS levin)

target_include_directories(levin
  PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src/Include>
    $<INSTALL_INTERFACE:include>
  PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src/Internal)
target_link_libraries(levin PUBLIC Eigen3::Eigen)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(levin PRIVATE -Wall -Wextra -Wno-unknown-pragmas)
endif()

option(LEVIN_WITH_SANITIZERS "Build library and tests with ASan+UBSan" OFF)
if(LEVIN_WITH_SANITIZERS)
  if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer)
    add_link_options(-fsanitize=address,undefined)
  else()
    message(WARNING "LEVIN_WITH_SANITIZERS is supported for GNU/Clang only")
  endif()
endif()

install(TARGETS levin EXPORT LevinLibTargets ARCHIVE DESTINATION lib)
install(
  FILES ${LEVIN_PUBLIC_HEADERS}
  DESTINATION include)
install(
  EXPORT LevinLibTargets
  NAMESPACE LevinLib::
  DESTINATION lib/cmake/LevinLib)

enable_testing()
option(LEVIN_BUILD_TESTS "Build LevinLib tests" ON)
if(LEVIN_BUILD_TESTS)
  set(BUILD_GMOCK OFF CACHE BOOL "" FORCE)
  set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
  FetchContent_Declare(
    googletest
    GIT_REPOSITORY https://github.com/google/googletest.git
    GIT_TAG v1.14.0
    GIT_SHALLOW TRUE
    SYSTEM
    EXCLUDE_FROM_ALL)
  FetchContent_MakeAvailable(googletest)
  add_subdirectory(tests)
endif()

option(LEVIN_BUILD_DEMO "Build LevinLib GUI demo" ON)
if(LEVIN_BUILD_DEMO)
  add_subdirectory(demo)
endif()
