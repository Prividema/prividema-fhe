pvda_add_test_runner(test_common
    SOURCES
        test_error.c
        test_log.c
        test_math.c
    LIBRARIES PVDA_COMMON PVDA_UTEST_UTILS PVDA_CORE
)
