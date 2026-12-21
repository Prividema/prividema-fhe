
set(UTEST_UTILS_SRCS
    src/test_utils.c
    src/stat_utils.c
    src/ggsw_utils.c
    src/glwegadget_utils.c
    # Adapter test helper, used by the tests of the layers above
    ../adapter/fault_injection.c
)

add_library(PVDA_UTEST_UTILS ${UTEST_UTILS_SRCS})

# Set the output library name explicitly
set_target_properties(PVDA_UTEST_UTILS PROPERTIES OUTPUT_NAME pvdautestutils)
pvda_set_strict(PVDA_UTEST_UTILS)

target_link_libraries(PVDA_UTEST_UTILS PUBLIC PVDA_TEST_HARNESS PRIVATE PVDA_GLWE PVDA_COMMON PVDA_GGSW PVDA_ADAPTER)

# Include directories
target_include_directories(PVDA_UTEST_UTILS
    PUBLIC
    include/
    ../adapter/
)
