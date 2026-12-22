# Each test compares simulated field values with a known answer.
function(add_emwave_physics_test target)
  add_executable(${target} ${ARGN})
  target_link_libraries(${target} PRIVATE emwave_core)
  add_test(NAME ${target} COMMAND ${target})
  # One thread each, so that `ctest -j` does not oversubscribe the machine.
  set_tests_properties(${target} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
endfunction()

add_emwave_physics_test(physics_reference_tests test_reference.c)
add_emwave_physics_test(physics_boundary_tests test_boundary.c)
add_emwave_physics_test(physics_cavity_tests test_cavity.c)
add_emwave_physics_test(physics_source_tests test_sources.c)
add_emwave_physics_test(physics_slab_tests test_slab.c)

# This one sets the number of threads itself. If its OpenMP runtime is not the one
# the solver uses, the solver keeps this default instead, and the results differ.
set_tests_properties(physics_reference_tests PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=3")
