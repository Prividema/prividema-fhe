pvda_add_test_runner(test_hebits
    SOURCES
        test_cmux.c
    LIBRARIES PVDA_UTEST_UTILS PVDA_HEBITS PVDA_GGSW
)
