pvda_add_test_runner(test_schemes
    SOURCES
        test_hebits.c
        test_hefp_encoding.c
        test_heint_encdec.c
        test_heint_helpers.c
        test_montgomery.c
        test_scheme_roundtrip.c
    LIBRARIES PVDA_SCHEMES PVDA_UTEST_UTILS PVDA_GGSW
)
