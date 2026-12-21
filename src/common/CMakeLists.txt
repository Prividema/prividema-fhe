add_library(PVDA_COMMON
    compat.c
    log.c
    math.c
    scratch.c
    status.c
)
set_target_properties(PVDA_COMMON PROPERTIES OUTPUT_NAME pvdacommon)
pvda_set_strict(PVDA_COMMON)

# include/: public headers. src/: internal headers of the library, for its own targets and its tests.
target_include_directories(PVDA_COMMON
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/src>
)
