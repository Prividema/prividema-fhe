pvda_add_test_runner(test_hefp REMOTE
    SOURCES
        test_encoder.c
        test_scaled_ciphertext.c
    LIBRARIES PVDA_UTEST_UTILS
)
