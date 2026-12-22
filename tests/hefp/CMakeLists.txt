pvda_add_test_runner(test_hefp
    SOURCES
        test_encoder.c
    LIBRARIES PVDA_UTEST_UTILS PVDA_HEFP PVDA_GLWE
)
