# Tests of what the command-line tool reports. Registered from tests/unit.

add_test(NAME cli_sweep_stdout_is_csv
  COMMAND ${CMAKE_COMMAND}
    -DCLI=$<TARGET_FILE:emwave_cli>
    -DCONFIG=${CMAKE_CURRENT_SOURCE_DIR}/empty_guide.json
    -P ${CMAKE_CURRENT_SOURCE_DIR}/check_sweep_stdout.cmake
  WORKING_DIRECTORY "${EMWAVE_TEST_TMP_DIR}")

add_emwave_check_test(cli_profile_tests SOURCES test_cli_profile.c)
target_compile_definitions(cli_profile_tests PRIVATE
  TEST_TMP_DIR="${EMWAVE_TEST_TMP_DIR}")

add_emwave_check_test(sparameter_tests SOURCES test_sparameters.c)
set_tests_properties(sparameter_tests PROPERTIES
  WORKING_DIRECTORY "${EMWAVE_TEST_TMP_DIR}/sparameters")
file(MAKE_DIRECTORY "${EMWAVE_TEST_TMP_DIR}/sparameters")
