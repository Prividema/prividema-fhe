# ----------------------------------------
# Build COMMON shared library
# ----------------------------------------

# Source files for COMMON
set(COMMON_SRCS
    compat.c
    logger.c
    math_utils.c
    montgomery_arith.c
    scratch.c
    utils.c
)

# Create a shared library named COMMON
add_library(PVDA_COMMON ${COMMON_SRCS})

# Set the output library name explicitly
set_target_properties(PVDA_COMMON PROPERTIES OUTPUT_NAME pvdacommon)
pvda_set_strict(PVDA_COMMON)

# Link dependencies
target_link_libraries(PVDA_COMMON PRIVATE)

# Include directories
target_include_directories(PVDA_COMMON
    PUBLIC
        ${PVDA_INCLUDE_DIR}/common                 # Public headers for consumers
)
