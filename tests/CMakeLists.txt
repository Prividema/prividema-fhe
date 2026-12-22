# Unit tests: one folder and one runner per module, one CTest entry per test (see cmake/PvdaTests.cmake).
# harness/ is the test framework, utils/ the helpers shared by the runners.
add_subdirectory(harness)
add_subdirectory(utils)
add_subdirectory(adapter)
add_subdirectory(common)
add_subdirectory(poly)
add_subdirectory(glwe)
add_subdirectory(ggsw)
add_subdirectory(heint)
add_subdirectory(hefp)
add_subdirectory(hebits)

# Every test_*.c in a test folder must belong to a runner (utils/ holds helpers, not tests)
pvda_check_test_sources(harness adapter common poly glwe ggsw heint hefp hebits)

# Project rules (naming, portability, layers), plus the symbols our libraries export. LTO archives hold compiler
# bitcode that plain nm can't read, so the symbol check is skipped in Release builds.
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
  set(libs PVDA_COMMON PVDA_ADAPTER PVDA_POLY PVDA_GLWE PVDA_GGSW PVDA_HEINT PVDA_HEFP PVDA_HEBITS)
  list(TRANSFORM libs REPLACE "(.+)" "$<TARGET_FILE:\\1>")
  add_test(NAME rules
           COMMAND Python3::Interpreter ${PROJECT_SOURCE_DIR}/tools/rules/check_rules.py
                   "$<$<NOT:$<CONFIG:Release>>:--nm;${libs}>"
           COMMAND_EXPAND_LISTS)
endif()
