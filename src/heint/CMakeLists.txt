add_library(PVDA_HEINT
    encoder.c
    montgomery.c)
set_target_properties(PVDA_HEINT PROPERTIES OUTPUT_NAME pvdaheint)
pvda_set_strict(PVDA_HEINT)
target_link_libraries(PVDA_HEINT PUBLIC PVDA_POLY PVDA_ADAPTER PVDA_COMMON)
