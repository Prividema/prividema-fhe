# ----------------------------------------
# Build GLWE shared library
# ----------------------------------------

# Source files for GLWE
set(GLWE_SRCS
    glwe_arithmetic.c
    glwe_params.c
    glwe_ciphertext.c
    glwe_key.c
)

# Create a shared library named GLWE
add_library(PVDA_GLWE ${GLWE_SRCS})

# Set the output library name explicitly
set_target_properties(PVDA_GLWE PROPERTIES OUTPUT_NAME pvdaglwe)
pvda_set_strict(PVDA_GLWE)

# Link dependencies
target_link_libraries(PVDA_GLWE PUBLIC PVDA_POLY PVDA_ADAPTER PVDA_COMMON)

# Include directories
target_include_directories(PVDA_GLWE
    PUBLIC
        ${PVDA_INCLUDE_DIR}/core/glwe/        # Public headers for consumers
)
