cmake_minimum_required(VERSION 3.20)
project(EmWaveC C CXX)
set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

enable_testing()

# Find OpenMP for parallel processing
find_package(OpenMP)

option(EMWAVE_ENABLE_UI "Build SDL-based visualization front-ends" ON)
set(EMWAVE_UI_AVAILABLE OFF)
if (EMWAVE_ENABLE_UI)
    # Prefer config packages (vcpkg provides them) but fall back gracefully.
    find_package(SDL2 CONFIG QUIET)
    if (NOT TARGET SDL2::SDL2 AND DEFINED VCPKG_INSTALLED_DIR AND DEFINED VCPKG_TARGET_TRIPLET)
        set(_SDL2_DIR_CANDIDATE "${VCPKG_INSTALLED_DIR}/${VCPKG_TARGET_TRIPLET}/share/sdl2")
        if (EXISTS "${_SDL2_DIR_CANDIDATE}/SDL2Config.cmake")
            set(SDL2_DIR "${_SDL2_DIR_CANDIDATE}" CACHE PATH "SDL2 config path" FORCE)
            find_package(SDL2 CONFIG QUIET)
        endif()
    endif()
    if (NOT TARGET SDL2::SDL2)
        find_package(SDL2 QUIET)
    endif()

    find_package(SDL2_ttf CONFIG QUIET)
    if (NOT TARGET SDL2_ttf::SDL2_ttf AND DEFINED VCPKG_INSTALLED_DIR AND DEFINED VCPKG_TARGET_TRIPLET)
        set(_SDL2_TTF_DIR_CANDIDATE "${VCPKG_INSTALLED_DIR}/${VCPKG_TARGET_TRIPLET}/share/SDL2_ttf")
        if (EXISTS "${_SDL2_TTF_DIR_CANDIDATE}/SDL2_ttfConfig.cmake")
            set(SDL2_ttf_DIR "${_SDL2_TTF_DIR_CANDIDATE}" CACHE PATH "SDL2_ttf config path" FORCE)
            find_package(SDL2_ttf CONFIG QUIET)
        endif()
    endif()
    if (NOT TARGET SDL2_ttf::SDL2_ttf)
        find_package(SDL2_ttf QUIET)
    endif()

    if (TARGET SDL2::SDL2 AND TARGET SDL2_ttf::SDL2_ttf)
        set(EMWAVE_UI_AVAILABLE ON)
    else()
        message(WARNING "SDL2 or SDL2_ttf not found - building headless CLI target only")
    endif()
endif()

# Source files for modular build
set(EMWAVE_CORE_SOURCES
    src/core/app_bootstrap.c
    src/core/fdtd_core.c
    src/core/boundary.c
    src/core/ports.c
    src/core/expr.c
    src/core/config_runtime.c
    src/core/sources.c
    src/core/materials.c
    src/core/material_library.c
    src/core/analysis.c
    src/core/config_loader.c
    src/app/cli_runner.c
    third_party/jsmn/jsmn.c
)

set(EMWAVE_UI_SOURCES
    src/ui/ui_controls.c
    src/ui/ui_render.c
    src/ui/ui_layout.c
)

# Build the SDL front-end only if SDL2 dependencies are present
set(EMWAVE_INCLUDE_DIRS
    "${CMAKE_CURRENT_SOURCE_DIR}/include"
    "${CMAKE_CURRENT_SOURCE_DIR}/src"
    "${CMAKE_CURRENT_SOURCE_DIR}/third_party/jsmn")

add_library(emwave_core STATIC ${EMWAVE_CORE_SOURCES})
target_include_directories(emwave_core PUBLIC ${EMWAVE_INCLUDE_DIRS})

add_library(emwave_solver STATIC
    src/core/app_bootstrap.c
    src/core/fdtd_core.c
    src/core/boundary.c
    src/core/expr.c
    src/core/config_runtime.c
    src/core/sources.c
    src/core/materials.c
    src/core/material_library.c
    src/core/config_loader.c
    third_party/jsmn/jsmn.c
)
target_include_directories(emwave_solver PUBLIC ${EMWAVE_INCLUDE_DIRS})
target_compile_definitions(emwave_solver PUBLIC EMWAVE_ENABLE_PORTS=0)

if (EMWAVE_UI_AVAILABLE)
    add_executable(emwave
        src/app/main_new.c
        ${EMWAVE_UI_SOURCES}
    )
    target_compile_definitions(emwave PRIVATE SDL_MAIN_HANDLED)
    target_link_libraries(emwave PRIVATE emwave_core SDL2::SDL2 SDL2_ttf::SDL2_ttf)

    # Dear ImGui front-end (SDL2 + SDL_Renderer backend)
    set(IMGUI_SOURCES
        third_party/imgui/imgui.cpp
        third_party/imgui/imgui_draw.cpp
        third_party/imgui/imgui_widgets.cpp
        third_party/imgui/imgui_tables.cpp
        third_party/imgui/backends/imgui_impl_sdl2.cpp
        third_party/imgui/backends/imgui_impl_sdlrenderer2.cpp
        src/app/main_imgui.cpp
        src/app/imgui/app_state.cpp
        src/app/imgui/capture.cpp
        src/app/imgui/composer.cpp
        src/app/imgui/composer_export.cpp
        src/app/imgui/composer_headless.cpp
        src/app/imgui/composer_render.cpp
        src/app/imgui/help_overlay.cpp
        src/app/imgui/input_keyboard.cpp
        src/app/imgui/input_mouse.cpp
        src/app/imgui/layout_theme.cpp
        src/app/imgui/main_window.cpp
        src/app/imgui/materials_panel.cpp
        src/app/imgui/measurements.cpp
        src/app/imgui/menu_bar.cpp
        src/app/imgui/panels.cpp
        src/app/imgui/png_writer.cpp
        src/app/imgui/scope_panel.cpp
        src/app/imgui/simulation_session.cpp
        src/app/imgui/sources_panel.cpp
        src/app/imgui/sparameters.cpp
        src/app/imgui/viewport.cpp
        src/app/imgui/viewport_context_menu.cpp
        src/app/imgui/viewport_overlay.cpp
        ${EMWAVE_UI_SOURCES}
        third_party/implot-0.16/implot.cpp
        third_party/implot-0.16/implot_items.cpp
    )

    add_executable(emwave_imgui ${IMGUI_SOURCES})
    target_include_directories(emwave_imgui PRIVATE
        ${EMWAVE_INCLUDE_DIRS}
        "${CMAKE_CURRENT_SOURCE_DIR}/third_party/implot-0.16"
        "${CMAKE_CURRENT_SOURCE_DIR}/third_party/imgui"
        "${CMAKE_CURRENT_SOURCE_DIR}/third_party/imgui/backends"
    )
    target_link_libraries(emwave_imgui PRIVATE emwave_core SDL2::SDL2 SDL2_ttf::SDL2_ttf)
    target_compile_definitions(emwave_imgui PRIVATE SDL_MAIN_HANDLED)
    set_target_properties(emwave_imgui PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES)
else()
    message(WARNING "SDL2 UI disabled - emwave target will not be built")
endif()

# Headless CLI target always builds
add_executable(emwave_cli src/app/main_cli.c)
target_link_libraries(emwave_cli PRIVATE emwave_core)

add_executable(render_layout_test
    src/ui/render_layout_test.c
    src/ui/ui_layout.c
)
target_include_directories(render_layout_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")

if (EMWAVE_UI_AVAILABLE)
    add_executable(colormap_test
        src/ui/colormap_test.c
        ${EMWAVE_UI_SOURCES}
    )
    target_compile_definitions(colormap_test PRIVATE SDL_MAIN_HANDLED)
    target_link_libraries(colormap_test PRIVATE emwave_core SDL2::SDL2 SDL2_ttf::SDL2_ttf)
    add_test(NAME colormap_test COMMAND colormap_test)

    add_executable(field_size_test
        src/ui/field_size_test.c
        ${EMWAVE_UI_SOURCES}
    )
    target_compile_definitions(field_size_test PRIVATE SDL_MAIN_HANDLED)
    target_link_libraries(field_size_test PRIVATE emwave_core SDL2::SDL2 SDL2_ttf::SDL2_ttf)
    add_test(NAME field_size_test COMMAND field_size_test)

    add_executable(cell_material_test src/ui/cell_material_test.c)
    target_include_directories(cell_material_test PRIVATE ${EMWAVE_INCLUDE_DIRS})
    target_compile_definitions(cell_material_test PRIVATE SDL_MAIN_HANDLED)
    target_link_libraries(cell_material_test PRIVATE emwave_core SDL2::SDL2)
    add_test(NAME cell_material_test COMMAND cell_material_test)
endif()

# Link OpenMP if available
if(OpenMP_C_FOUND)
    if(MSVC)
        # PUBLIC, so that every program uses the same OpenMP runtime as the solver.
        # With two runtimes in one program, each solver thread sees thread 0 of 1.
        target_compile_options(emwave_core PUBLIC /openmp:llvm)
    else()
        target_link_libraries(emwave_core PUBLIC OpenMP::OpenMP_C)
    endif()
    message(STATUS "OpenMP found - parallel processing enabled")
else()
    message(STATUS "OpenMP not found - sequential processing only")
endif()

option(EM_WAVE_ENABLE_BOUNDS_CHECK "Enable debug bounds checks on field accessors" OFF)

if(EM_WAVE_ENABLE_BOUNDS_CHECK)
    target_compile_definitions(emwave_core PUBLIC EMWAVE_BOUNDS_CHECK=1)
    if (TARGET emwave)
      target_compile_definitions(emwave PRIVATE EMWAVE_BOUNDS_CHECK=1)
    endif()
    target_compile_definitions(emwave_cli PRIVATE EMWAVE_BOUNDS_CHECK=1)
endif()

# libm is required when using GCC/Clang on Linux/Unix
if(NOT MSVC)
    target_link_libraries(emwave_core PUBLIC m)
endif()

# Warnings and MSVC-specific settings
if (MSVC)
  target_compile_options(emwave_core PRIVATE /W4 /permissive-)
  if (TARGET emwave)
    target_compile_options(emwave PRIVATE /W4 /permissive-)
  endif()
  target_compile_options(emwave_cli PRIVATE /W4 /permissive-)
  # Disable fopen deprecation warnings
  target_compile_definitions(emwave_core PRIVATE _CRT_SECURE_NO_WARNINGS)
  if (TARGET emwave)
    target_compile_definitions(emwave PRIVATE _CRT_SECURE_NO_WARNINGS)
  endif()
  target_compile_definitions(emwave_cli PRIVATE _CRT_SECURE_NO_WARNINGS)
  # Disable OpenMP collapse warnings
  if(OpenMP_C_FOUND)
    target_compile_options(emwave_core PRIVATE /wd4849)
  endif()
else()
  target_compile_options(emwave_core PRIVATE -Wall -Wextra -Wno-unused-parameter)
  if (TARGET emwave)
    target_compile_options(emwave PRIVATE -Wall -Wextra -Wno-unused-parameter)
  endif()
  target_compile_options(emwave_cli PRIVATE -Wall -Wextra -Wno-unused-parameter)
endif()

# Install to make a portable dist/
if (TARGET emwave)
  install(TARGETS emwave RUNTIME DESTINATION .)
endif()
install(TARGETS emwave_cli RUNTIME DESTINATION .)

if (EXISTS "${CMAKE_SOURCE_DIR}/assets")
  install(DIRECTORY assets/ DESTINATION assets)
endif()

set(EMWAVE_BUNDLED_FONT "${CMAKE_CURRENT_SOURCE_DIR}/third_party/fonts/DejaVuSans.ttf")

function(emwave_copy_bundled_font target_name)
  if (TARGET ${target_name})
    set(_EMWAVE_FONT_RUNTIME_DIR "$<TARGET_FILE_DIR:${target_name}>/assets/fonts")
    add_custom_command(TARGET ${target_name} POST_BUILD
      COMMAND ${CMAKE_COMMAND} -E make_directory "${_EMWAVE_FONT_RUNTIME_DIR}"
      COMMAND ${CMAKE_COMMAND} -E copy_if_different
        "${EMWAVE_BUNDLED_FONT}"
        "${_EMWAVE_FONT_RUNTIME_DIR}/DejaVuSans.ttf")
  endif()
endfunction()

emwave_copy_bundled_font(emwave)
emwave_copy_bundled_font(emwave_imgui)

install(FILES "${EMWAVE_BUNDLED_FONT}" DESTINATION assets/fonts)

add_test(NAME render_layout_test COMMAND render_layout_test)

add_test(NAME emwave_cli_smoke
  COMMAND emwave_cli
    --config "${CMAKE_SOURCE_DIR}/configs/waveguide.json"
    --run-steps=500)

add_test(NAME emwave_cli_sweep_smoke
  COMMAND emwave_cli
    --config "${CMAKE_SOURCE_DIR}/configs/waveguide.json"
    --run-mode=sweep)

# The solver uses several cores, so `ctest -j` runs these one by one.
set_tests_properties(emwave_cli_smoke emwave_cli_sweep_smoke PROPERTIES RUN_SERIAL TRUE)

set_tests_properties(emwave_cli_smoke PROPERTIES
  PASS_REGULAR_EXPRESSION "Simulation complete")

set_tests_properties(emwave_cli_sweep_smoke PROPERTIES
  PASS_REGULAR_EXPRESSION "Wrote sweep_s21.csv \\(15 points\\)")

if (EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tests/unit/CMakeLists.txt")
  add_subdirectory(tests/unit)
endif()

if (EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tests/physics/CMakeLists.txt")
  add_subdirectory(tests/physics)
endif()

if (EMWAVE_UI_AVAILABLE)
  add_subdirectory(tests/pictures)
  add_subdirectory(tests/ui)
endif()
