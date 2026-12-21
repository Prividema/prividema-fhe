pvda_add_test_runner(test_common
    SOURCES
        test_logger.c
        test_math_utils.c
        test_montgomery_arith.c
        test_utils_macros.c
    LIBRARIES PVDA_COMMON PVDA_UTEST_UTILS PVDA_CORE
)
