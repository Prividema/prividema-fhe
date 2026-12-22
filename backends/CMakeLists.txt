# ----------------------------------------
# Computation backends
#
# Every backend prividema can run on is imported here. Only the adapter
# (src/adapter/) calls them.
# ----------------------------------------

# spqlios-arithmetic (git submodule)
# Set as normal variables, which leaves the cache of a parent project unchanged. The policy keeps them when spqlios
# sets the cache variables of the same name.
set(CMAKE_POLICY_DEFAULT_CMP0126 NEW)
set(ENABLE_TESTING OFF)
# spqlios forces the Release build type into the cache when it is unset
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
# spqlios defaults to -Wall -Werror, which turns any new compiler warning in third-party code into a build failure.
# Off by default here. -DWARNING_PARANOID=ON turns it back on.
if(NOT DEFINED CACHE{WARNING_PARANOID})
  set(WARNING_PARANOID OFF CACHE BOOL "Build spqlios with -Wall -Werror")
endif()
# Its own libraries and headers are not installed: the pvda library contains its objects (see src/CMakeLists.txt)
add_subdirectory(spqlios-arithmetic EXCLUDE_FROM_ALL)
set_target_properties(libspqlios-static PROPERTIES C_VISIBILITY_PRESET hidden)
