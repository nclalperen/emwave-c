// ============================================================================
// emwave-c: Dear ImGui Front-End with Simulation Wizard
// ============================================================================

#include "config.h"
#include "types.h"
#include "analysis.h"
#include "app_bootstrap.h"
#include "ui_render.h"
#include "core/material_library.h"

#include "imgui.h"
#include "imgui_impl_sdl2.h"
#include "imgui_impl_sdlrenderer2.h"
#include "implot.h"

#include <SDL2/SDL.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <string>

#include "imgui/app_state.h"
#include "imgui/composer_export.h"
#include "imgui/composer_headless.h"
#include "imgui/input_mouse.h"
#include "imgui/layout_theme.h"
#include "imgui/main_window.h"
#include "imgui/materials_panel.h"
#include "imgui/simulation_session.h"
#include "imgui/sources_panel.h"
#include "imgui/sparameters.h"
#include "imgui/viewport.h"
#include "imgui/viewport_context_menu.h"
#include "imgui/viewport_overlay.h"

/* Next to the program first, so that the working folder does not matter. */
static std::string find_font_path() {
    if (char* base = SDL_GetBasePath()) {
        std::string bundled = std::string(base) + "assets/fonts/DejaVuSans.ttf";
        SDL_free(base);
        if (std::filesystem::exists(std::filesystem::u8path(bundled))) return bundled;
    }
    const char* candidates[] = {
        "third_party/fonts/DejaVuSans.ttf",
        "../third_party/fonts/DejaVuSans.ttf",
        "../../third_party/fonts/DejaVuSans.ttf",
        "assets/fonts/DejaVuSans.ttf"
    };
    for (const char* c : candidates) {
        if (std::filesystem::exists(c)) return c;
    }
    return std::string();
}

static void init_imgui(UiSession& ui) {
    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImPlot::CreateContext();
    ImGuiIO& io = ImGui::GetIO();
    io.ConfigFlags |= ImGuiConfigFlags_DockingEnable;
    io.FontGlobalScale = 1.0f;
    io.IniFilename = "imgui.ini";  // Enable layout persistence
    ui.has_saved_layout = std::filesystem::exists(io.IniFilename);

    float dpi_scale = 1.0f;
    int display_index = SDL_GetWindowDisplayIndex(ui.render->window);
    float ddpi = 0.0f, hdpi = 0.0f, vdpi = 0.0f;
    if (SDL_GetDisplayDPI(display_index, &ddpi, &hdpi, &vdpi) == 0 && ddpi > 1.0f) {
        dpi_scale = ddpi / 96.0f;
    }
    std::string font_path = find_font_path();
    float base_font_px = (dpi_scale > 1.4f) ? 18.0f * dpi_scale : 16.0f * dpi_scale;
    io.Fonts->Clear();
    if (!font_path.empty()) {
        io.Fonts->AddFontFromFileTTF(font_path.c_str(), base_font_px);
    } else {
        io.Fonts->AddFontDefault();
    }
    if (dpi_scale > 1.1f) {
        ImGui::GetStyle().ScaleAllSizes(dpi_scale * 0.9f);
    }

    ImGui_ImplSDL2_InitForSDLRenderer(ui.render->window, ui.render->renderer);
    ImGui_ImplSDLRenderer2_Init(ui.render->renderer);
}

/* Releases whatever init_session() managed to create. */
static void shutdown_session(UiSession& ui) {
    scope_free(&ui.scope);
    if (ui.render) {
        ImGui_ImplSDLRenderer2_Shutdown();
        ImGui_ImplSDL2_Shutdown();
        ImPlot::DestroyContext();
        ImGui::DestroyContext();
        if (ui.app.composer_preview_tex) {
            SDL_DestroyTexture(ui.app.composer_preview_tex);
            ui.app.composer_preview_tex = nullptr;
        }
        render_free(ui.render);
    }
    material_library_shutdown();
    simulation_bootstrap_shutdown(&ui.bootstrap);
}

/* Needs ui.bootstrap; on failure the caller still has to call shutdown_session(). */
static bool init_session(UiSession& ui) {
    AppState& app = ui.app;
    ui.sim = ui.bootstrap.sim;
    if (!ui.sim) return false;

    material_library_init();
    wizard_init_from_config(ui.wizard, &ui.bootstrap.config);
    app_state_init(app);

    ui.scale = (int)std::lround(kDefaultViewportZoom);
    ui.width = std::max(ui.sim->nx * ui.scale, kMinWindowWidth);
    ui.height = std::max(ui.sim->ny * ui.scale, kMinWindowHeight);
    app.viewport_zoom = kDefaultViewportZoom;

    ui.render = render_init("emwave-c (ImGui)", ui.width, ui.height);
    if (!ui.render) {
        std::fprintf(stderr, "Failed to initialise SDL renderer for ImGui front-end\n");
        return false;
    }
    SDL_GetWindowSize(ui.render->window, &app.window_width, &app.window_height);
    ui.render->scale = ui.scale;
    init_imgui(ui);

    // Oscilloscope for a single probe in the center
    if (!scope_init(&ui.scope, ui.sim->nx * ui.scale)) {
        std::fprintf(stderr, "Failed to initialise oscilloscope buffer\n");
        return false;
    }

    ui.last_layout = app.viewport_layout;
    ui.prev_counter = SDL_GetPerformanceCounter();
    return true;
}

static void draw_frame(UiSession& ui) {
    AppState& app = ui.app;
    SDL_Renderer* renderer = ui.render->renderer;

    if (ui.layout_load_requested) {
        ui.layout_load_requested = false;
        ui.layout_loaded = std::filesystem::exists("custom_layout.ini");
        if (ui.layout_loaded) ImGui::LoadIniSettingsFromDisk("custom_layout.ini");
        ui_log_add(&app, ui.layout_loaded ? "Layout loaded: custom_layout.ini" : "No saved layout: custom_layout.ini");
    }
    ImGui_ImplSDL2_NewFrame();
    ImGui_ImplSDLRenderer2_NewFrame();
    ImGui::NewFrame();
    draw_main_window(ui);

    step_simulation(ui);
    update_frame_timing(ui);
    update_display_scales(ui);
    render_viewport_texture(ui);

    SDL_SetRenderDrawColor(renderer,
                           ui.viewport_clear_color.r,
                           ui.viewport_clear_color.g,
                           ui.viewport_clear_color.b,
                           ui.viewport_clear_color.a);
    SDL_RenderClear(renderer);

    draw_viewport_overlay(ui);

    app.paint_material_id = ui.paint_material_id;
    draw_material_browser(&app, &ui.paint_material_id);
    app.paint_material_id = ui.paint_material_id;
    draw_sparameter_window(&app);
    draw_smith_chart(&app);

    // Last, so the modals are on top of the dock space and the overlays
    draw_new_source_modal(ui);
    draw_new_block_modal(ui);

    ImGui::Render();
    ImGui_ImplSDLRenderer2_RenderDrawData(ImGui::GetDrawData(), renderer);
    take_requested_snapshot(ui);
    process_composer_requests(ui);
    SDL_RenderPresent(renderer);
}

int main(int argc, char** argv) {
    HeadlessComposerOpts headless = parse_headless_composer_args(argc, argv);
    UiSession ui;
    int bootstrap_status = simulation_bootstrap_from_args(argc, argv, &ui.bootstrap);
    if (bootstrap_status == 0) return 0;  /* help shown or invalid config */
    if (bootstrap_status < 0) return 1;

    if (!init_session(ui)) {
        shutdown_session(ui);
        return 1;
    }
    if (headless.enabled) {
        bool ok = run_headless_composer(ui, headless);
        shutdown_session(ui);
        return ok ? 0 : 1;
    }

    ui.app.accent_color = accent_from_palette(ui.current_accent);
    ui_render_set_colormap((ColorMapMode)ui.current_colormap);
    refresh_theme(ui);

    while (ui.running) {
        update_split_layout(ui);
        process_events(ui);
        ui.wizard.advanced = !ui.app.basic_mode;
        draw_frame(ui);
        render_wait_for_next_frame(ui.render);
    }

    shutdown_session(ui);
    return 0;
}
