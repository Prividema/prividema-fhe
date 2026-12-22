# An external project that uses the installed library. Configured and run by the package tests (see ../CMakeLists.txt).
cmake_minimum_required(VERSION 3.21)
project(pvda_package_test LANGUAGES C CXX)

# Only the library under test, never another installed one
find_package(pvda REQUIRED CONFIG NO_DEFAULT_PATH PATHS ${PVDA_PREFIX})
enable_testing()

foreach(lang c cpp)
  add_executable(use_pvda_${lang} main.${lang})
  target_link_libraries(use_pvda_${lang} PRIVATE pvda::pvda)
  add_test(NAME use_pvda_${lang} COMMAND use_pvda_${lang})
endforeach()
target_compile_features(use_pvda_c PRIVATE c_std_17)
target_compile_features(use_pvda_cpp PRIVATE cxx_std_11)
