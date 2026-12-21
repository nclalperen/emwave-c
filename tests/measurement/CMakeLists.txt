# Tests of what the command-line tool reports. Registered from tests/unit.

add_test(NAME cli_sweep_stdout_is_csv
  COMMAND ${CMAKE_COMMAND}
    -DCLI=$<TARGET_FILE:emwave_cli>
    -DCONFIG=${CMAKE_CURRENT_SOURCE_DIR}/empty_guide.json
    -P ${CMAKE_CURRENT_SOURCE_DIR}/check_sweep_stdout.cmake
  WORKING_DIRECTORY "${EMWAVE_TEST_TMP_DIR}")

add_test(NAME cli_sweep_refuses_unusable_scene
  COMMAND ${CMAKE_COMMAND}
    -DCLI=$<TARGET_FILE:emwave_cli>
    -DCONFIG=${CMAKE_CURRENT_SOURCE_DIR}/open_space.json
    "-DREASON=Port 1 .*not between two metal walls"
    -P ${CMAKE_CURRENT_SOURCE_DIR}/check_sweep_refused.cmake
  WORKING_DIRECTORY "${EMWAVE_TEST_TMP_DIR}")

add_test(NAME cli_sweep_refuses_unstable_scene
  COMMAND ${CMAKE_COMMAND}
    -DCLI=$<TARGET_FILE:emwave_cli>
    -DCONFIG=${CMAKE_CURRENT_SOURCE_DIR}/unstable_guide.json
    "-DREASON=the fields grew without limit"
    -P ${CMAKE_CURRENT_SOURCE_DIR}/check_sweep_refused.cmake
  WORKING_DIRECTORY "${EMWAVE_TEST_TMP_DIR}")

add_emwave_check_test(cli_profile_tests SOURCES test_cli_profile.c)
target_compile_definitions(cli_profile_tests PRIVATE
  TEST_TMP_DIR="${EMWAVE_TEST_TMP_DIR}")

# These write sweep_s21.csv into the current directory, so each gets its own.
foreach(name sparameter_tests scene_tests)
  file(MAKE_DIRECTORY "${EMWAVE_TEST_TMP_DIR}/${name}")
endforeach()

add_emwave_check_test(sparameter_tests SOURCES test_sparameters.c)
set_tests_properties(sparameter_tests PROPERTIES
  WORKING_DIRECTORY "${EMWAVE_TEST_TMP_DIR}/sparameter_tests")

add_emwave_check_test(scene_tests SOURCES test_scenes.c)
target_compile_definitions(scene_tests PRIVATE
  CONFIGS_DIR="${CMAKE_SOURCE_DIR}/configs")
set_tests_properties(scene_tests PROPERTIES
  WORKING_DIRECTORY "${EMWAVE_TEST_TMP_DIR}/scene_tests")

# The solver uses every core. Two of these at once would slow each other down many
# times over, so `ctest -j` runs them one by one.
set_tests_properties(cli_sweep_stdout_is_csv cli_sweep_refuses_unusable_scene
  cli_sweep_refuses_unstable_scene cli_profile_tests sparameter_tests scene_tests
  PROPERTIES RUN_SERIAL TRUE)
