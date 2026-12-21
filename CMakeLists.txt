cmake_minimum_required(VERSION 3.21)
project(prividema-fhe VERSION 0.1.0 LANGUAGES C)

# compile_commands.json for tooling (clangd, clang-tidy); it is generated, never committed
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# ----------------------------------------
# Build type: Debug unless asked otherwise.
# Must be set before add_subdirectory(backends): spqlios forces Release when it is unset.
# ----------------------------------------
get_property(PVDA_MULTI_CONFIG GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if(NOT PVDA_MULTI_CONFIG AND NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Debug CACHE STRING "Build type: Debug, Release, RelWithDebInfo or MinSizeRel" FORCE)
endif()

# ----------------------------------------
# Build Options
# ----------------------------------------
# Note on CMake cache:
# When you first configure the project with specific options (e.g., -DBUILD_TESTS=ON),
# the values are stored in CMake's cache at build/CMakeCache.txt.
# If you later re-run CMake without specifying the option, it will reuse the cached value,
# which may not be what you expect.
#
# Example:
#   cmake .. -DBUILD_TESTS=ON   # BUILD_TESTS is set to ON
#   cmake ..                    # BUILD_TESTS will still be ON due to cache
#
# To reset, either:
#   - Use -U option to remove cached variables
#   - Delete the CMakeCache.txt file manually

option(BUILD_TESTS "Build the Tests" ON)
option(BUILD_EXAMPLES "Build the examples" ON)
option(BUILD_BENCHMARKS "Build the benchmarks" OFF)
option(PROFILING_OPTIONS "Add options to allow for proper profiling even in release-like builds" OFF)
option(BUILD_NATIVE "Enable march=native optimisations" OFF)
option(ENABLE_ASAN "Build with AddressSanitizer" OFF)
option(ENABLE_UBSAN "Build our code with UndefinedBehaviorSanitizer (stops at the first error)" OFF)
option(BUILD_DOCS "Build the documentation using Doxygen" OFF)
option(OPENSSL_BACKEND "Allow using OpenSSL for some backend mathematics (for now RNG)" OFF)

# ----------------------------------------
# Options that apply to every target, spqlios included
# ----------------------------------------
if(ENABLE_ASAN)
  if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    add_compile_options(-fsanitize=address -fno-omit-frame-pointer)
    add_link_options(-fsanitize=address)
    message(STATUS "AddressSanitizer enabled")
  else()
    message(WARNING "ENABLE_ASAN is only supported with GCC and Clang")
  endif()
endif()
# UBSan instruments only our targets (see pvda_set_strict): spqlios relies on signed shifts that UBSan reports
if(ENABLE_UBSAN)
  if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    add_link_options(-fsanitize=undefined)
    message(STATUS "UndefinedBehaviorSanitizer enabled on our targets")
  else()
    message(WARNING "ENABLE_UBSAN is only supported with GCC and Clang")
  endif()
endif()

if(PROFILING_OPTIONS)
  add_compile_options(-fno-omit-frame-pointer -g)
endif()

if(BUILD_NATIVE)
  if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang|IntelLLVM")
    include(CheckCCompilerFlag)
    check_c_compiler_flag("-march=native" COMPILER_SUPPORTS_MARCH_NATIVE)

    if(COMPILER_SUPPORTS_MARCH_NATIVE)
      add_compile_options(-march=native)
      message(STATUS "Native optimization (-march=native) enabled.")
    else()
      message(WARNING "-march=native is not supported by this compiler.")
    endif()

  elseif(MSVC)
    message(STATUS "MSVC detected. -march=native skipped (manual /arch flag required).")
  endif()

endif()

# ----------------------------------------
# Options for our own targets only (strict C17, LTO in Release): see cmake/PvdaTarget.cmake
# ----------------------------------------
include(${PROJECT_SOURCE_DIR}/cmake/PvdaTarget.cmake)

# ----------------------------------------
# Project layout
#
#   backends/  Third-party computation backends (spqlios-arithmetic, ...)
#   include/   Public headers (include/pvda/<module>/)
#   src/       Sources, private and internal headers, one folder per module
#   adapter/   Links between prividema and the backends: converts prividema data
#              into backend data and dispatches calls to the selected backend
#   pvda/      The prividema library itself (core, schemes)
# ----------------------------------------
set(PVDA_INCLUDE_DIR    ${PROJECT_SOURCE_DIR}/pvda/include)
set(ADAPTER_INCLUDE_DIR ${PROJECT_SOURCE_DIR}/adapter/include)

# ----------------------------------------
# Unit tests setup (shared by pvda and adapter)
# ----------------------------------------
if(BUILD_TESTS)
  message(STATUS "Building Test Files")
  enable_testing()
  include(${PROJECT_SOURCE_DIR}/cmake/PvdaTests.cmake)
endif()

# ----------------------------------------
# Backends, adapter and library
# ----------------------------------------
add_subdirectory(backends)
add_subdirectory(src)
add_subdirectory(adapter)
add_subdirectory(pvda)
if(BUILD_TESTS)
  add_subdirectory(tests)
endif()

# ----------------------------------------
# Build examples if enabled
# ----------------------------------------
if(BUILD_EXAMPLES)
  message(STATUS "Building Example Files")
  add_subdirectory(examples)
endif()

if(BUILD_BENCHMARKS)
  message(STATUS "Building Benchmark Files")
  add_subdirectory(benchmarks)
endif()

# ----------------------------------------
# Doxygen documentation
# ----------------------------------------
if(BUILD_DOCS)
  find_package(Doxygen REQUIRED)
  if(DOXYGEN_FOUND)
    set(DOXYGEN_IN ${CMAKE_CURRENT_SOURCE_DIR}/docs/Doxyfile.in)
    set(DOXYGEN_OUT ${CMAKE_CURRENT_BINARY_DIR}/Doxyfile)
    configure_file(${DOXYGEN_IN} ${DOXYGEN_OUT} @ONLY)

    add_custom_target(doc_html ALL
            COMMAND ${DOXYGEN_EXECUTABLE} ${DOXYGEN_OUT}
            WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
            COMMENT "Generating HTML documentation from Markdown"
            VERBATIM
        )
  else()
    message(WARNING "Doxygen needs to be installed to generate the documentation")
  endif()
endif()
