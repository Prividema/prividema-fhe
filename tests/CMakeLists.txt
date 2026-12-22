# Unit tests: one folder and one runner per module, one CTest entry per test (see cmake/PvdaTests.cmake).
# harness/ is the test framework, utils/ the helpers shared by the runners.
add_subdirectory(harness)
add_subdirectory(utils)
add_subdirectory(adapter)
add_subdirectory(common)
add_subdirectory(poly)
add_subdirectory(glwe)
add_subdirectory(ggsw)
add_subdirectory(heint)
add_subdirectory(hefp)
add_subdirectory(hebits)
add_subdirectory(faults)

# Every test_*.c in a test folder must belong to a runner (utils/ holds helpers, not tests)
pvda_check_test_sources(harness adapter common poly glwe ggsw heint hefp hebits faults)

# Project rules (naming, portability, layers), the symbols of our objects, and what the shared library exports
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND AND CMAKE_NM)
  set(rules_args --nm-tool ${CMAKE_NM} --nm $<TARGET_OBJECTS:pvda_objects>)
  if(BUILD_SHARED_LIBS AND NOT WIN32)
    list(APPEND rules_args --exports $<TARGET_FILE:pvda>)
  endif()
  add_test(NAME rules
           COMMAND Python3::Interpreter ${PROJECT_SOURCE_DIR}/tools/rules/check_rules.py ${rules_args}
           COMMAND_EXPAND_LISTS)
endif()

# Installs the library, then builds and runs an external C and C++ project with it. A static library built with a
# sanitizer only links in projects that use the same sanitizer. An absolute library directory ignores --prefix.
if(PVDA_INSTALL AND NOT PVDA_ENABLE_ASAN AND NOT PVDA_ENABLE_UBSAN AND NOT IS_ABSOLUTE "${CMAKE_INSTALL_LIBDIR}")
  set(package_dir ${CMAKE_CURRENT_BINARY_DIR}/package)

  # The external project uses the same toolchain
  set(package_cache ${CMAKE_CURRENT_BINARY_DIR}/package-cache.cmake)
  set(content "")
  foreach(var CMAKE_MAKE_PROGRAM CMAKE_TOOLCHAIN_FILE CMAKE_C_COMPILER CMAKE_CXX_COMPILER CMAKE_C_FLAGS CMAKE_CXX_FLAGS
              CMAKE_EXE_LINKER_FLAGS CMAKE_OSX_ARCHITECTURES CMAKE_OSX_SYSROOT CMAKE_OSX_DEPLOYMENT_TARGET
              OPENSSL_ROOT_DIR)
    if(${var})
      string(APPEND content "set(${var} [==[${${var}}]==] CACHE STRING \"\")\n")
    endif()
  endforeach()
  file(WRITE ${package_cache} "${content}")

  add_test(NAME package/clean COMMAND ${CMAKE_COMMAND} -E rm -rf ${package_dir})
  add_test(NAME package/install
           COMMAND ${CMAKE_COMMAND} --install ${PROJECT_BINARY_DIR} --config $<CONFIG> --prefix ${package_dir}/prefix)
  add_test(NAME package/use
           COMMAND ${CMAKE_CTEST_COMMAND} -C $<CONFIG>
                   --build-and-test ${CMAKE_CURRENT_SOURCE_DIR}/package ${package_dir}/build
                   --build-generator ${CMAKE_GENERATOR} --build-makeprogram ${CMAKE_MAKE_PROGRAM}
                   --build-options -C ${package_cache} -DPVDA_PREFIX=${package_dir}/prefix -DCMAKE_BUILD_TYPE=$<CONFIG>
                   --test-command ${CMAKE_CTEST_COMMAND} --output-on-failure -C $<CONFIG>)
  set_tests_properties(package/clean package/install PROPERTIES FIXTURES_SETUP pvda_package)
  set_tests_properties(package/install PROPERTIES DEPENDS package/clean)
  set_tests_properties(package/use PROPERTIES FIXTURES_REQUIRED pvda_package)
endif()
