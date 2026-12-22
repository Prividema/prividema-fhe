add_library(PVDA_HEFP
    encoder.c)
set_target_properties(PVDA_HEFP PROPERTIES OUTPUT_NAME pvdahefp)
pvda_set_strict(PVDA_HEFP)
target_link_libraries(PVDA_HEFP PUBLIC PVDA_POLY PVDA_ADAPTER PVDA_COMMON)
