pvda_add_test_runner(test_adapter
    SOURCES
        test_biv_dft.c
        test_nt.c
        test_rng.c
    LIBRARIES PVDA_ADAPTER PVDA_UTEST_UTILS PVDA_CORE
)
