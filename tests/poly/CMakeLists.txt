pvda_add_test_runner(test_poly REMOTE
    SOURCES
        test_biv.c
        test_poly_properties.c
        test_sample.c
        test_univ.c
        test_znx_mp.c
    LIBRARIES PVDA_UTEST_UTILS
)
