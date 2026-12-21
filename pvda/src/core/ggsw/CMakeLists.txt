# ----------------------------------------
# Build GGSW shared library
# ----------------------------------------

# Source files for GGSW
set(GGSW_SRCS
    ggsw_arithmetic.c
    ggsw_ciphertext.c
    ggsw_params.c
    ggsw_key.c
    glwegadget_arithmetic.c
    glwegadget_ciphertext.c
    glwegadget_key.c
)

# Create a shared library named GGSW
add_library(PVDA_GGSW ${GGSW_SRCS})

# Set the output library name explicitly
set_target_properties(PVDA_GGSW PROPERTIES OUTPUT_NAME pvdaggsw)
pvda_set_strict(PVDA_GGSW)

# Link dependencies: bivGGSW depends on GLWE, COMMON and BACKEND
target_link_libraries(PVDA_GGSW PRIVATE PVDA_GLWE PVDA_COMMON PVDA_ADAPTER)

# Include directories
target_include_directories(PVDA_GGSW
    PUBLIC
        ${PVDA_INCLUDE_DIR}/core/ggsw
)
