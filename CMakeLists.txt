cmake_minimum_required(VERSION 3.21)
project(prividema-fhe VERSION 0.1.0 LANGUAGES C)

# compile_commands.json for tooling (clangd, clang-tidy); it is generated, never committed
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# ----------------------------------------
# Build type: Debug unless asked otherwise.
# Must be set before add_subdirectory(backends): spqlios forces Release when it is unset.
# ----------------------------------------
get_property(PVDA_MULTI_CONFIG GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if(PROJECT_IS_TOP_LEVEL AND NOT PVDA_MULTI_CONFIG AND NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Debug CACHE STRING "Build type: Debug, Release, RelWithDebInfo or MinSizeRel" FORCE)
endif()

# ----------------------------------------
# Build Options
# ----------------------------------------
# Note on CMake cache:
# When you first configure the project with specific options (e.g., -DPVDA_BUILD_TESTS=ON),
# the values are stored in CMake's cache at build/CMakeCache.txt.
# If you later re-run CMake without specifying the option, it will reuse the cached value,
# which may not be what you expect.
#
# Example:
#   cmake .. -DPVDA_BUILD_TESTS=ON   # PVDA_BUILD_TESTS is set to ON
#   cmake ..                         # PVDA_BUILD_TESTS will still be ON due to cache
#
# To reset, either:
#   - Use -U option to remove cached variables
#   - Delete the CMakeCache.txt file manually

option(PVDA_BUILD_TESTS "Build the Tests" ${PROJECT_IS_TOP_LEVEL})
option(PVDA_BUILD_EXAMPLES "Build the examples" ${PROJECT_IS_TOP_LEVEL})
option(BUILD_SHARED_LIBS "Build pvda as a shared library" OFF)
option(PVDA_INSTALL "Add pvda to the install target" ${PROJECT_IS_TOP_LEVEL})
option(PVDA_BUILD_BENCHMARKS "Build the benchmarks" OFF)
option(PVDA_PROFILING_OPTIONS "Add options to allow for proper profiling even in release-like builds" OFF)
option(PVDA_BUILD_NATIVE "Enable march=native optimisations" OFF)
option(PVDA_ENABLE_ASAN "Build with AddressSanitizer" OFF)
option(PVDA_ENABLE_UBSAN "Build our code with UndefinedBehaviorSanitizer (stops at the first error)" OFF)
option(PVDA_BUILD_DOCS "Build the documentation using Doxygen" OFF)
option(PVDA_OPENSSL_BACKEND "Allow using OpenSSL for some backend mathematics (for now RNG)" OFF)

# ----------------------------------------
# Options that apply to every target, spqlios included
# ----------------------------------------
if(PVDA_ENABLE_ASAN)
  if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    add_compile_options(-fsanitize=address -fno-omit-frame-pointer)
    add_link_options(-fsanitize=address)
    message(STATUS "AddressSanitizer enabled")
  else()
    message(WARNING "PVDA_ENABLE_ASAN is only supported with GCC and Clang")
  endif()
endif()
# UBSan instruments only our targets (see pvda_set_strict): spqlios relies on signed shifts that UBSan reports
if(PVDA_ENABLE_UBSAN)
  if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    add_link_options(-fsanitize=undefined)
    message(STATUS "UndefinedBehaviorSanitizer enabled on our targets")
  else()
    message(WARNING "PVDA_ENABLE_UBSAN is only supported with GCC and Clang")
  endif()
endif()

if(PVDA_PROFILING_OPTIONS)
  add_compile_options(-fno-omit-frame-pointer -g)
endif()

if(PVDA_BUILD_NATIVE)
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
# Options for our own targets only (strict C17, warnings): see cmake/PvdaTarget.cmake
# ----------------------------------------
include(${PROJECT_SOURCE_DIR}/cmake/PvdaTarget.cmake)
include(GNUInstallDirs)

# ----------------------------------------
# Project layout
#
#   backends/  Third-party computation backends (spqlios-arithmetic, ...)
#   include/   Public headers (include/pvda/<module>/)
#   src/       Sources, private and internal headers, one folder per module
#   tests/     Test harness, helpers and unit tests, one folder per module
# ----------------------------------------

# ----------------------------------------
# Unit tests setup
# ----------------------------------------
if(PVDA_BUILD_TESTS)
  message(STATUS "Building Test Files")
  enable_testing()
  include(${PROJECT_SOURCE_DIR}/cmake/PvdaTests.cmake)
endif()

# ----------------------------------------
# Backends and library
# ----------------------------------------
add_subdirectory(backends)
add_subdirectory(src)
if(PVDA_BUILD_TESTS)
  add_subdirectory(tests)
endif()

# ----------------------------------------
# Build examples if enabled
# ----------------------------------------
if(PVDA_BUILD_EXAMPLES)
  message(STATUS "Building Example Files")
  add_subdirectory(examples)
endif()

if(PVDA_BUILD_BENCHMARKS)
  message(STATUS "Building Benchmark Files")
  add_subdirectory(benchmarks)
endif()

# ----------------------------------------
# Doxygen documentation
# ----------------------------------------
if(PVDA_BUILD_DOCS)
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
