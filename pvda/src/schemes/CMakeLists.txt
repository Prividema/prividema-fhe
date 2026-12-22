# ----------------------------------------
# Build SCHEMES library
# ----------------------------------------

# Create SCHEMES library
add_library(PVDA_SCHEMES
hebits.c
hefp.c
hefp_internals.c
heint.c
montgomery.c)

# Set the output library name explicitly
set_target_properties(PVDA_SCHEMES PROPERTIES OUTPUT_NAME pvda_schemes)
pvda_set_strict(PVDA_SCHEMES)

target_link_libraries(PVDA_SCHEMES PRIVATE PVDA_COMMON PVDA_ADAPTER PVDA_GGSW)
# Include directories
target_include_directories(PVDA_SCHEMES
    PUBLIC
        ${PVDA_INCLUDE_DIR}/schemes   # Public headers for consumers
)
