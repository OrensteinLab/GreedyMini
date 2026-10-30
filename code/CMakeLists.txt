cmake_minimum_required(VERSION 3.20)
project(GreedyMini VERSION 1.5.0 LANGUAGES CXX)

# Set the C++ standard to C++20
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Default build type to Release if not specified
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build." FORCE)
endif()

# Check for BOOST_ROOT environment variable or CMake variable
if(DEFINED ENV{BOOST_ROOT} AND NOT DEFINED BOOST_ROOT)
  set(BOOST_ROOT $ENV{BOOST_ROOT})
endif()

# Fast check if BOOST_ROOT points directly to a valid Boost directory
if(DEFINED BOOST_ROOT AND EXISTS "${BOOST_ROOT}/boost/multiprecision/cpp_int.hpp")
  set(Boost_INCLUDE_DIRS "${BOOST_ROOT}")
  set(Boost_FOUND TRUE)
  message(STATUS "Using specified BOOST_ROOT headers: ${BOOST_ROOT}")
endif()

# GitHub Actions Windows runners often provide BOOST_ROOT_1_83_0 or pre-installed Boost in C:/hostedtoolcache
if(WIN32 AND NOT DEFINED BOOST_ROOT AND NOT DEFINED ENV{BOOST_ROOT})
  file(GLOB RUNNER_BOOST_DIRS "C:/hostedtoolcache/windows/Boost/*")
  if(RUNNER_BOOST_DIRS)
    list(GET RUNNER_BOOST_DIRS -1 LATEST_RUNNER_BOOST)
    set(BOOST_ROOT "${LATEST_RUNNER_BOOST}")
    message(STATUS "Auto-detected GitHub runner Boost directory: ${BOOST_ROOT}")
  endif()
endif()

# Find Boost (Multiprecision is header-only)
find_package(Boost 1.70 QUIET)

if(Boost_FOUND)
  message(STATUS "Found Boost via find_package: ${Boost_INCLUDE_DIRS}")
else()
  # If find_package didn't find Boost, search common system header locations
  message(STATUS "Searching common Boost header locations...")
  find_path(BOOST_CUSTOM_INCLUDE_DIR "boost/multiprecision/cpp_int.hpp"
    HINTS
      ${BOOST_ROOT}
      $ENV{BOOST_ROOT}
      ${BOOST_ROOT}/include
      $ENV{BOOST_ROOT}/include
      $ENV{CONDA_PREFIX}/Library/include
      $ENV{CONDA_PREFIX}/include
      /usr/include
      /usr/local/include
      /opt/homebrew/include
      /usr/local/opt/boost/include
      "C:/local/boost_*"
      "C:/vcpkg/installed/x64-windows/include"
      "$ENV{USERPROFILE}/anaconda3/Library/include"
      "$ENV{USERPROFILE}/Documents/GitHub/vcpkg/installed/x64-windows/include"
    PATH_SUFFIXES
      include
      boost-1_86
      boost-1_85
      boost-1_84
      boost-1_83
      boost-1_82
      boost-1_81
      boost-1_80
  )
  if(BOOST_CUSTOM_INCLUDE_DIR)
    message(STATUS "Found Boost headers at: ${BOOST_CUSTOM_INCLUDE_DIR}")
    set(Boost_INCLUDE_DIRS ${BOOST_CUSTOM_INCLUDE_DIR})
    set(Boost_FOUND TRUE)
  else()
    message(FATAL_ERROR "Boost headers not found! Please set BOOST_ROOT or install libboost-dev.")
  endif()
endif()

# Application source files
set(SOURCES
  Minimizers.cpp
  canonical.cpp
  density_and_gc.cpp
  functions.cpp
  particular.cpp
  runs.cpp
  swapper.cpp
  tools.cpp
)

add_executable(GreedyMini ${SOURCES})

target_include_directories(GreedyMini PRIVATE
  ${CMAKE_CURRENT_SOURCE_DIR}
  ${Boost_INCLUDE_DIRS}
)

# Compiler options & optimizations
if(MSVC)
  target_compile_options(GreedyMini PRIVATE
    /O2 /Oi /Ot /GL /std:c++20 /W3 /permissive- /EHsc /utf-8
  )
  target_link_options(GreedyMini PRIVATE
    /LTCG /OPT:REF /OPT:ICF
  )
else()
  target_compile_options(GreedyMini PRIVATE
    -O3 -Wall -Wextra -pthread
  )
  target_link_libraries(GreedyMini PRIVATE pthread)
endif()

# Also create an alias/symlink or identical target for Minimizers if needed
add_custom_target(copy_binary ALL
  COMMAND ${CMAKE_COMMAND} -E copy_if_different
    $<TARGET_FILE:GreedyMini>
    $<TARGET_FILE_DIR:GreedyMini>/Minimizers${CMAKE_EXECUTABLE_SUFFIX}
  DEPENDS GreedyMini
  COMMENT "Creating Minimizers alias executable"
)

# Install target
install(TARGETS GreedyMini RUNTIME DESTINATION bin)
