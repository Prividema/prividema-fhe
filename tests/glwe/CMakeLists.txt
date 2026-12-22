pvda_add_test_runner(test_glwe REMOTE
    SOURCES
        test_glwe.c
        test_glwe_arithmetic.c
        test_glwe_ciphertext.c
        test_glwe_ct_params.c
        test_glwe_key.c
        test_glwe_properties.c
    LIBRARIES PVDA_UTEST_UTILS
)
