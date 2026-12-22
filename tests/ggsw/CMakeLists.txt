pvda_add_test_runner(test_ggsw REMOTE
    SOURCES
        test_automorphisms.c
        test_encryption.c
        test_ggsw_ciphertext.c
        test_ggsw_core.c
        test_ggsw_ct_params.c
        test_ggsw_encrypt.c
        test_ggsw_external_product.c
        test_ggsw_key.c
        test_ggsw_properties.c
        test_glwe_to_glwe_ksk.c
        test_glwegadget_encrypt.c
        test_glwegadget_half_product.c
        test_secret_wiping.c
        test_trace_expand.c
    LIBRARIES PVDA_UTEST_UTILS
)
