# A scene without waveguide walls has no S-parameters: the sweep must exit with
# code 1, say why, and print no results.
execute_process(
  COMMAND "${CLI}" --config=${CONFIG} --run-mode=sweep
  OUTPUT_VARIABLE out ERROR_VARIABLE err RESULT_VARIABLE rc)
if (NOT rc EQUAL 1)
  message(FATAL_ERROR "Expected exit code 1, got ${rc}:\n${err}")
endif()
if (NOT err MATCHES "Error: Port 1 .*not between two metal walls")
  message(FATAL_ERROR "The reason is missing from stderr:\n${err}")
endif()
if (out MATCHES "(^|\n)[^#\r\n]")
  message(FATAL_ERROR "Results were printed for an unusable scene:\n${out}")
endif()
