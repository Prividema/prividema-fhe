# ------------------------------------------------------------
# Per-target settings for our own code (never for third-party code under backends/)
# ------------------------------------------------------------

include(CheckIPOSupported)
check_ipo_supported(RESULT PVDA_IPO_SUPPORTED OUTPUT PVDA_IPO_ERROR LANGUAGES C)
if(NOT PVDA_IPO_SUPPORTED)
  message(STATUS "LTO not supported, Release builds will not use it: ${PVDA_IPO_ERROR}")
endif()

# pvda_enable_lto(<target>)
#
# Link-time optimization in Release only. Applied to every target of ours (libraries and the executables
# that link them), so that GCC never has to link LTO objects without LTO.
function(pvda_enable_lto target)
  if(PVDA_IPO_SUPPORTED)
    set_property(TARGET ${target} PROPERTY INTERPROCEDURAL_OPTIMIZATION_RELEASE TRUE)
  endif()
endfunction()

# pvda_set_strict(<target>)
#
# Strict ISO C17: no compiler extensions, no variable-length arrays.
function(pvda_set_strict target)
  set_target_properties(${target} PROPERTIES
      C_STANDARD 17
      C_STANDARD_REQUIRED ON
      C_EXTENSIONS OFF
  )
  if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(${target} PRIVATE -pedantic -Wvla)
  endif()
  pvda_enable_lto(${target})
endfunction()
