# Runs a sweep and checks that stdout is one header line plus one CSV row per
# sweep point, with nothing else in it.
set(points 3)
execute_process(
  COMMAND "${CLI}" --config=${CONFIG} --run-mode=sweep --sweep-points=${points}
          --sweep-steps=100 --profile
  OUTPUT_VARIABLE out ERROR_VARIABLE err RESULT_VARIABLE rc)
if (NOT rc EQUAL 0)
  message(FATAL_ERROR "emwave_cli exited with ${rc}:\n${err}")
endif()

string(REPLACE "\r" "" out "${out}")
string(REGEX REPLACE "\n$" "" out "${out}")
string(REPLACE "\n" ";" lines "${out}")

list(POP_FRONT lines header)
if (NOT header MATCHES "^# freq_Hz,s21_mag(,[A-Za-z0-9_]+)*$")
  message(FATAL_ERROR "First line of stdout is not the CSV header: '${header}'")
endif()
string(REGEX MATCHALL "," header_commas "${header}")

list(LENGTH lines row_count)
if (NOT row_count EQUAL points)
  message(FATAL_ERROR "Expected ${points} rows after the header, got ${row_count}:\n${out}")
endif()

set(number "[-+]?[0-9]+(\\.[0-9]+)?([eE][-+]?[0-9]+)?")
foreach(line IN LISTS lines)
  string(REGEX MATCHALL "," commas "${line}")
  if (NOT line MATCHES "^${number}(,${number})+$" OR NOT "${commas}" STREQUAL "${header_commas}")
    message(FATAL_ERROR "Not a CSV row matching the header: '${line}'")
  endif()
endforeach()

if (NOT err MATCHES "Progress: " OR NOT err MATCHES "Profile: ")
  message(FATAL_ERROR "Progress and profile notes are missing from stderr:\n${err}")
endif()
