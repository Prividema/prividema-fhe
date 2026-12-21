add_library(PVDA_GLWE
    params.c
    glwe.c
    dft.c
    sk.c)
set_target_properties(PVDA_GLWE PROPERTIES OUTPUT_NAME pvdaglwe)
pvda_set_strict(PVDA_GLWE)
target_link_libraries(PVDA_GLWE PUBLIC PVDA_POLY PVDA_ADAPTER PVDA_COMMON)
