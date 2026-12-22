add_library(PVDA_GGSW
    params.c
    ggsw.c
    gadget.c
    key.c
    expand.c)
set_target_properties(PVDA_GGSW PROPERTIES OUTPUT_NAME pvdaggsw)
pvda_set_strict(PVDA_GGSW)
target_link_libraries(PVDA_GGSW PUBLIC PVDA_GLWE PVDA_POLY PVDA_ADAPTER PVDA_COMMON)
