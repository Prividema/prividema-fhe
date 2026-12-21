# ----------------------------------------
# Computation backends
#
# Every backend prividema can run on is imported here. The adapter
# (see adapter/) is the only part of the project that links to them.
# ----------------------------------------

# spqlios-arithmetic (git submodule)
# Disable spqlios internal tests
set(ENABLE_TESTING OFF CACHE BOOL "Disable Tests" FORCE)
# spqlios defaults to -Wall -Werror, which turns any new compiler warning in third-party code into a build failure.
# Off by default here; -DWARNING_PARANOID=ON still turns it back on.
if(NOT DEFINED CACHE{WARNING_PARANOID})
  set(WARNING_PARANOID OFF CACHE BOOL "Build spqlios with -Wall -Werror")
endif()
add_subdirectory(spqlios-arithmetic)
