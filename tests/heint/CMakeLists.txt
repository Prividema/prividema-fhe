pvda_add_test_runner(test_heint REMOTE
    SOURCES
        test_encoder.c
        test_montgomery.c
        test_ntt_root.c
    LIBRARIES PVDA_UTEST_UTILS
)
