enable_language(CXX)

set(BENCHMARK_ENABLE_GTEST_TESTS OFF CACHE BOOL "Disable Google Benchmark's internal tests" FORCE)
set(BENCHMARK_ENABLE_INSTALL OFF CACHE BOOL "" FORCE)
# Google Benchmark
include(FetchContent)
FetchContent_Declare(
  benchmark
  GIT_REPOSITORY https://github.com/google/benchmark.git
  GIT_TAG        v1.9.5
  CMAKE_ARGS     -DBENCHMARK_ENABLE_GTEST_TESTS=OFF -DBENCHMARK_ENABLE_ASSEMBLY_TESTS=OFF
)
FetchContent_MakeAvailable(benchmark)
set(BENCHMARK_ENABLE_TESTING OFF CACHE BOOL "" FORCE)
set(BENCHMARK_ENABLE_ASSEMBLY_TESTS OFF CACHE BOOL "" FORCE)

# Collect all test source files
file(GLOB BENCH_FILES bench*.c bench*.cpp)

# Create test executables for each test file
foreach(bench_file ${BENCH_FILES})
  # Get filename without extension
  get_filename_component(bench_name ${bench_file} NAME_WE)

  # Create executable
  add_executable(${bench_name} ${bench_file} utils.cpp)

  # Link with the main project library
  target_link_libraries(${bench_name} PRIVATE pvda_internal benchmark::benchmark_main)

endforeach()

add_executable(bench_all ${BENCH_FILES} utils.cpp)
target_link_libraries(bench_all PRIVATE pvda_internal benchmark::benchmark_main)
