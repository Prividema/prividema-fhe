# ------------------------------------------------------------
# The pvda library: every module, and the objects of the backends
# ------------------------------------------------------------

set(PVDA_SOURCES
    common/compat.c
    common/log.c
    common/math.c
    common/scratch.c
    common/status.c

    adapter/backend.c
    adapter/rng.c
    adapter/rng_generic.c
    adapter/impls/rng_cpu.c
    adapter/impls/spqlios_alias.c

    poly/biv.c
    poly/sample.c
    poly/univ.c

    glwe/dft.c
    glwe/glwe.c
    glwe/params.c
    glwe/sk.c

    ggsw/expand.c
    ggsw/gadget.c
    ggsw/ggsw.c
    ggsw/key.c
    ggsw/params.c

    heint/encoder.c
    heint/montgomery.c

    hefp/encoder.c

    hebits/cmux.c
)
if(PVDA_OPENSSL_BACKEND)
  find_package(OpenSSL REQUIRED)
  list(APPEND PVDA_SOURCES adapter/impls/rng_openssl.c)
endif()

# Compiled once, for the library and for the tests
add_library(pvda_objects OBJECT ${PVDA_SOURCES})
pvda_set_strict(pvda_objects)
set_target_properties(pvda_objects PROPERTIES
    POSITION_INDEPENDENT_CODE ON
    C_VISIBILITY_PRESET hidden
)
target_compile_definitions(pvda_objects PRIVATE PVDA_BUILDING_LIBRARY)
target_include_directories(pvda_objects PRIVATE
    ${PROJECT_SOURCE_DIR}/include
    ${PROJECT_SOURCE_DIR}/src
    ${PROJECT_SOURCE_DIR}/backends/spqlios-arithmetic/spqlios/arithmetic
)
if(PVDA_OPENSSL_BACKEND)
  target_compile_definitions(pvda_objects PRIVATE PVDA_OPENSSL_BACKEND)
  target_link_libraries(pvda_objects PRIVATE OpenSSL::Crypto)
endif()

# pvda_link_dependencies(<target>)
#
# Links the libraries that the objects of pvda need.
function(pvda_link_dependencies target)
  if(UNIX AND NOT APPLE)
    target_link_libraries(${target} PRIVATE m)
  endif()
  if(WIN32)
    target_link_libraries(${target} PRIVATE bcrypt)
  endif()
  if(PVDA_OPENSSL_BACKEND)
    target_link_libraries(${target} PRIVATE OpenSSL::Crypto)
  endif()
endfunction()

# ------------------------------------------------------------
# pvda: static, or shared with BUILD_SHARED_LIBS. Only the public API is exported from the shared library.
# ------------------------------------------------------------
add_library(pvda objects.c $<TARGET_OBJECTS:pvda_objects> $<TARGET_OBJECTS:libspqlios-static>)
add_library(pvda::pvda ALIAS pvda)
set_target_properties(pvda PROPERTIES
    VERSION ${PROJECT_VERSION}
    SOVERSION ${PROJECT_VERSION_MAJOR}.${PROJECT_VERSION_MINOR}
)
target_include_directories(pvda PUBLIC
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
pvda_link_dependencies(pvda)

if(BUILD_SHARED_LIBS)
  target_compile_definitions(pvda_objects PRIVATE PVDA_SHARED_LIBRARY)
  target_compile_definitions(pvda INTERFACE PVDA_SHARED_LIBRARY)
  # The assembly files of spqlios ignore the visibility preset
  if(UNIX AND NOT APPLE)
    target_link_options(pvda PRIVATE LINKER:--version-script=${CMAKE_CURRENT_SOURCE_DIR}/pvda.map)
    set_target_properties(pvda PROPERTIES LINK_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/pvda.map)
  endif()
endif()

# ------------------------------------------------------------
# pvda_internal: the same objects with the internal headers, for the tests and the benchmarks
# ------------------------------------------------------------
add_library(pvda_internal STATIC EXCLUDE_FROM_ALL objects.c
    $<TARGET_OBJECTS:pvda_objects> $<TARGET_OBJECTS:libspqlios-static>)
target_include_directories(pvda_internal PUBLIC ${PROJECT_SOURCE_DIR}/include ${PROJECT_SOURCE_DIR}/src)
pvda_link_dependencies(pvda_internal)

# ------------------------------------------------------------
# Install: the library, the public headers and a CMake package
# ------------------------------------------------------------
if(PVDA_INSTALL)
  include(CMakePackageConfigHelpers)
  set(PVDA_CMAKE_DIR ${CMAKE_INSTALL_LIBDIR}/cmake/pvda)

  install(TARGETS pvda EXPORT pvda-targets
      ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
      LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
      RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
  install(DIRECTORY ${PROJECT_SOURCE_DIR}/include/pvda DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
      FILES_MATCHING PATTERN "*.h")
  install(EXPORT pvda-targets NAMESPACE pvda:: DESTINATION ${PVDA_CMAKE_DIR})

  configure_package_config_file(${PROJECT_SOURCE_DIR}/cmake/pvda-config.cmake.in
      ${CMAKE_CURRENT_BINARY_DIR}/pvda-config.cmake
      INSTALL_DESTINATION ${PVDA_CMAKE_DIR})
  write_basic_package_version_file(${CMAKE_CURRENT_BINARY_DIR}/pvda-config-version.cmake
      COMPATIBILITY SameMinorVersion)
  install(FILES
      ${CMAKE_CURRENT_BINARY_DIR}/pvda-config.cmake
      ${CMAKE_CURRENT_BINARY_DIR}/pvda-config-version.cmake
      DESTINATION ${PVDA_CMAKE_DIR})
  # The library contains the objects of spqlios
  install(FILES ${PROJECT_SOURCE_DIR}/LICENSE DESTINATION ${CMAKE_INSTALL_DATADIR}/licenses/pvda)
  install(FILES ${PROJECT_SOURCE_DIR}/backends/spqlios-arithmetic/LICENSE
      DESTINATION ${CMAKE_INSTALL_DATADIR}/licenses/pvda RENAME LICENSE.spqlios-arithmetic)
endif()
