
# Collect all test source files
file(GLOB TEST_FILES *.c)

# Create test executables for each test file
foreach(test_file ${TEST_FILES})
  # Get filename without extension
  get_filename_component(test_name ${test_file} NAME_WE)

  # Create executable
  add_executable(${test_name} ${test_file})
  pvda_set_strict(${test_name})

  # Link with the main project library
  target_link_libraries(${test_name} PVDA_GGSW PVDA_SCHEMES)

  # Add include path for headers
  target_include_directories(${test_name} PRIVATE ${PVDA_INCLUDE_DIR})

endforeach()
