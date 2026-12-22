add_library(PVDA_HEBITS
    cmux.c)
set_target_properties(PVDA_HEBITS PROPERTIES OUTPUT_NAME pvdahebits)
pvda_set_strict(PVDA_HEBITS)
target_link_libraries(PVDA_HEBITS PUBLIC PVDA_GGSW PVDA_GLWE PVDA_ADAPTER PVDA_COMMON)
