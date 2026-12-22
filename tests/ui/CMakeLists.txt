# Uses the simple app the way a hand does: mouse events in, drawn pixels out.

add_executable(simple_mouse_tests
  test_simple_mouse.c
  "${CMAKE_SOURCE_DIR}/src/ui/ui_controls.c"
  "${CMAKE_SOURCE_DIR}/src/ui/ui_render.c"
  "${CMAKE_SOURCE_DIR}/src/ui/ui_layout.c")
target_link_libraries(simple_mouse_tests PRIVATE emwave_core SDL2::SDL2 SDL2_ttf::SDL2_ttf)
target_compile_definitions(simple_mouse_tests PRIVATE SDL_MAIN_HANDLED
  TEST_FONT="${CMAKE_SOURCE_DIR}/third_party/fonts/DejaVuSans.ttf")
# Next to the apps, where the SDL libraries are.
set_target_properties(simple_mouse_tests PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}")

add_test(NAME simple_mouse_tests COMMAND simple_mouse_tests)
