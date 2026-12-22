# ------------------------------------------------------------
# Per-target settings for our own code (never for third-party code under backends/)
# ------------------------------------------------------------

option(PVDA_WARNINGS_AS_ERRORS "Treat warnings in our own code as errors" OFF)

# The warning set of our own code
set(PVDA_WARNING_FLAGS -Wall -Wextra -Wpedantic -Wvla -Wformat=2 -Wshadow -Wcast-qual)

# pvda_set_strict(<target>)
#
# Strict ISO C17 (no compiler extensions, no variable-length arrays), the project's warning set, and UBSan
# when PVDA_ENABLE_UBSAN is on.
function(pvda_set_strict target)
  set_target_properties(${target} PROPERTIES
      C_STANDARD 17
      C_STANDARD_REQUIRED ON
      C_EXTENSIONS OFF
  )
  if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(${target} PRIVATE ${PVDA_WARNING_FLAGS})
    if(PVDA_WARNINGS_AS_ERRORS)
      target_compile_options(${target} PRIVATE -Werror)
    endif()
    if(PVDA_ENABLE_UBSAN)
      target_compile_options(${target} PRIVATE -fsanitize=undefined -fno-sanitize-recover=undefined -fno-omit-frame-pointer)
    endif()
  endif()
endfunction()
