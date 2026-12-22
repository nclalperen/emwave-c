# Saves pictures with the apps' own code and opens them with an independent reader.

find_package(Python3 COMPONENTS Interpreter)
if (NOT Python3_FOUND)
  message(WARNING "Python 3 not found - the saved pictures will not be tested")
  return()
endif()

add_executable(picture_tests
  test_pictures.cpp
  "${CMAKE_SOURCE_DIR}/src/app/imgui/capture.cpp"
  "${CMAKE_SOURCE_DIR}/src/app/imgui/png_writer.cpp"
  "${CMAKE_SOURCE_DIR}/src/ui/ui_render.c"
  "${CMAKE_SOURCE_DIR}/src/ui/ui_layout.c")
target_include_directories(picture_tests PRIVATE
  "${CMAKE_SOURCE_DIR}/src/app"
  "${CMAKE_SOURCE_DIR}/third_party/imgui")
target_link_libraries(picture_tests PRIVATE emwave_core SDL2::SDL2 SDL2_ttf::SDL2_ttf)
target_compile_definitions(picture_tests PRIVATE SDL_MAIN_HANDLED)
# Next to the apps, where the SDL libraries are.
set_target_properties(picture_tests PROPERTIES
  CXX_STANDARD 17
  CXX_STANDARD_REQUIRED YES
  RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}")
if (MSVC)
  target_compile_definitions(picture_tests PRIVATE _CRT_SECURE_NO_WARNINGS)
endif()

set(_PICTURE_DIR "${CMAKE_BINARY_DIR}/test-tmp/pictures")
file(MAKE_DIRECTORY "${_PICTURE_DIR}")

add_test(NAME pictures_save COMMAND picture_tests "${_PICTURE_DIR}")
add_test(NAME pictures_open
  COMMAND Python3::Interpreter "${CMAKE_CURRENT_SOURCE_DIR}/check_pictures.py" "${_PICTURE_DIR}")
set_tests_properties(pictures_save PROPERTIES FIXTURES_SETUP saved_pictures)
set_tests_properties(pictures_open PROPERTIES FIXTURES_REQUIRED saved_pictures)
