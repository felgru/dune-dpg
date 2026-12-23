cmake_minimum_required(VERSION 3.25)
project(dune-dpg CXX)

if(NOT (dune-common_DIR OR dune-common_ROOT OR
      "${CMAKE_PREFIX_PATH}" MATCHES ".*dune-common.*"))
    string(REPLACE  ${CMAKE_PROJECT_NAME} dune-common dune-common_DIR
      ${PROJECT_BINARY_DIR})
endif()

#find dune-common and set the module path
find_package(dune-common REQUIRED)
list(APPEND CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/cmake/modules"
  ${dune-common_MODULE_PATH})

#include the dune macros
include(DuneMacros)

if(dune-common_VERSION VERSION_GREATER_EQUAL 2.12)
# deactivate global include-directories
dune_policy(SET DP_DEFAULT_INCLUDE_DIRS NEW)
dune_policy(SET DP_SUGGESTED_MODULE_DEPENDENCIES_REQUIRED_DOWNSTREAM NEW)
endif()

# start a dune project with information from dune.module
dune_project()
if(dune-common_VERSION VERSION_GREATER_EQUAL 2.12)
dune_add_library(dunedpg INTERFACE
  EXPORT_NAME DPG
  LINK_LIBRARIES ${DUNE_LIBS})
target_link_libraries(dunedpg INTERFACE Eigen3::Eigen)

# set include directories for dunedpg library
dune_default_include_directories(dunedpg INTERFACE)
endif()

add_subdirectory("src")
add_subdirectory("dune")
add_subdirectory("doc")
add_subdirectory("cmake/modules")

# finalize the dune project, e.g. generating config.h etc.
if(dune-common_VERSION VERSION_GREATER_EQUAL 2.10)
  finalize_dune_project()
else()
  finalize_dune_project(GENERATE_CONFIG_H_CMAKE)
endif()
