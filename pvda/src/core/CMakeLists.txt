# ----------------------------------------
# Build the GGSW module and the CORE interface
# ----------------------------------------

add_subdirectory(ggsw)

# CORE interface library
add_library(PVDA_CORE INTERFACE)
target_link_libraries(PVDA_CORE INTERFACE PVDA_GGSW PVDA_GLWE)

