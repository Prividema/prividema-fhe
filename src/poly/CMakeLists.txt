add_library(PVDA_POLY
    univ.c
    biv.c
    sample.c)
set_target_properties(PVDA_POLY PROPERTIES OUTPUT_NAME pvdapoly)
pvda_set_strict(PVDA_POLY)
target_link_libraries(PVDA_POLY PUBLIC PVDA_ADAPTER PVDA_COMMON)
if(UNIX AND NOT APPLE)
  target_link_libraries(PVDA_POLY PRIVATE m)
endif()
