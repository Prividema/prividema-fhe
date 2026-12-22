pvda_add_test_runner(test_adapter REMOTE
    SOURCES
        test_biv_dft.c
        test_rng.c
        test_scratch.c
    LIBRARIES PVDA_UTEST_UTILS
)
