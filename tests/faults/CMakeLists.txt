# The sources of the library compiled with the allocation functions of alloc_faults.h in place of the standard ones.
# They define every pvda symbol, so the linker takes none from pvda_internal.
get_target_property(pvda_sources pvda_objects SOURCES)
get_target_property(pvda_source_dir pvda_objects SOURCE_DIR)
list(TRANSFORM pvda_sources PREPEND ${pvda_source_dir}/)
add_library(pvda_fault_objects OBJECT ${pvda_sources})
pvda_set_strict(pvda_fault_objects)
target_include_directories(pvda_fault_objects PRIVATE $<TARGET_PROPERTY:pvda_objects,INCLUDE_DIRECTORIES>)
target_compile_definitions(pvda_fault_objects PRIVATE
    $<TARGET_PROPERTY:pvda_objects,COMPILE_DEFINITIONS>
    malloc=pvda_test_malloc
    calloc=pvda_test_calloc
    free=pvda_test_free
    aligned_alloc=pvda_test_aligned_alloc
    _aligned_malloc=pvda_test_aligned_malloc
    _aligned_free=pvda_test_aligned_free
)

pvda_add_test_runner(test_faults REMOTE
    SOURCES
        test_alloc_failures.c
    LIBRARIES PVDA_UTEST_UTILS
)
target_sources(test_faults PRIVATE alloc_faults.c $<TARGET_OBJECTS:pvda_fault_objects>)
