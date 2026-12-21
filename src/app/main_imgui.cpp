// ============================================================================
// emwave-c: Dear ImGui Front-End with Simulation Wizard
// ============================================================================

#include "config.h"
#include "types.h"
#include "analysis.h"
#include "app_bootstrap.h"
#include "fdtd_core.h"
#include "ui_render.h"
#include "materials.h"
#include "boundary.h"
#include "sources.h"
#include "expr.h"
#include "core/material_library.h"

#include "imgui.h"
#include "imgui_internal.h"
#include "imgui_impl_sdl2.h"
#include "imgui_impl_sdlrenderer2.h"
#include "implot.h"

#include <SDL2/SDL.h>
#include <SDL2/SDL_ttf.h>

#include <cstdio>
#include <cstring>
#include <cstdarg>
#include <cctype>
#include <cmath>
#include <vector>
#include <algorithm>
#include <fstream>
#include <sstream>
#include <filesystem>
#include <string>
#include <system_error>
#include <sys/stat.h>
#include <ctime>
#include <cstdlib>
#ifdef _WIN32
#include <process.h>
#endif
#ifdef _WIN32
#define NOMINMAX
#include <windows.h>
#include <shellapi.h>
#include <direct.h>
#else
#include <strings.h>
#define _stricmp strcasecmp
#endif

#include "imgui/app_state.h"
#include "imgui/capture.h"
#include "imgui/composer.h"
#include "imgui/composer_export.h"
#include "imgui/composer_headless.h"
#include "imgui/composer_render.h"
#include "imgui/help_overlay.h"
#include "imgui/input_keyboard.h"
#include "imgui/input_mouse.h"
#include "imgui/layout_theme.h"
#include "imgui/main_window.h"
#include "imgui/materials_panel.h"
#include "imgui/measurements.h"
#include "imgui/menu_bar.h"
#include "imgui/panels.h"
#include "imgui/png_writer.h"
#include "imgui/scope_panel.h"
#include "imgui/simulation_session.h"
#include "imgui/sources_panel.h"
#include "imgui/sparameters.h"
#include "imgui/viewport.h"
#include "imgui/viewport_context_menu.h"
#include "imgui/viewport_overlay.h"

static std::string find_font_path() {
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

    ui.vmax_smooth = (ui.sim->step_Ez_absmax > 0.0) ? ui.sim->step_Ez_absmax : 1.0;
    ui.last_layout = app.viewport_layout;
    ui.prev_counter = SDL_GetPerformanceCounter();
    return true;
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

    AppState& app = ui.app;
    WizardState& wizard = ui.wizard;
    SimulationState*& sim = ui.sim;
    RenderContext* render = ui.render;
    ImGuiIO& io = ImGui::GetIO();

    while (ui.running) {
        update_split_layout(ui);
        process_events(ui);

        wizard.advanced = !app.basic_mode;
        ImGui_ImplSDL2_NewFrame();
        ImGui_ImplSDLRenderer2_NewFrame();
        ImGui::NewFrame();
        draw_main_window(ui);

        step_simulation(ui);
        update_frame_timing(ui);
        update_display_scales(ui);
        render_viewport_texture(ui);
        SDL_SetRenderDrawColor(render->renderer,
                               ui.viewport_clear_color.r,
                               ui.viewport_clear_color.g,
                               ui.viewport_clear_color.b,
                               ui.viewport_clear_color.a);
        SDL_RenderClear(render->renderer);
        draw_viewport_overlay(ui);

        app.paint_material_id = ui.paint_material_id;
        draw_material_browser(&app, &ui.paint_material_id);
        app.paint_material_id = ui.paint_material_id;
        draw_sparameter_window(&app);
        draw_smith_chart(&app);
        ImGuiViewport* main_viewport = ImGui::GetMainViewport();

        // -----------------------------------------------------------------
        // Toolbar: New Source modal (opened from source tool)
        // Moved to end of frame to ensure it is on top of DockSpace/overlays
        // -----------------------------------------------------------------
        if (app.new_source_request_open) {
            ImGui::OpenPopup("New Source");
            app.new_source_modal_open = true;
            app.placing_source = false; // stop placement preview while the modal is up
            app.new_source_request_open = false;
        }
        bool new_source_popup_open = ImGui::IsPopupOpen("New Source", ImGuiPopupFlags_AnyPopupId);
        if (new_source_popup_open) {
            ImGui::SetNextWindowSize(ImVec2(520.0f, 0.0f), ImGuiCond_FirstUseEver);
            ImGui::SetNextWindowPos(ImVec2(main_viewport->Pos.x + main_viewport->Size.x * 0.5f,
                                           main_viewport->Pos.y + main_viewport->Size.y * 0.5f),
                                    ImGuiCond_FirstUseEver,
                                    ImVec2(0.5f, 0.5f));
        }
        bool popup_open_flag = true;
        bool new_source_begin = ImGui::BeginPopupModal("New Source",
                                                       &popup_open_flag,
                                                       ImGuiWindowFlags_AlwaysAutoResize |
                                                       ImGuiWindowFlags_NoSavedSettings);
        if (new_source_begin) {
            // Force-enable this window in case any disabled scope leaked in
            ImGui::PushItemFlag(ImGuiItemFlags_Disabled, false);
            ImGui::PushStyleVar(ImGuiStyleVar_Alpha, 1.0f);

            // Instrumentation: report ImGui state to diagnose frozen modal
            ImGuiIO& io = ImGui::GetIO();
            ImGuiContext& g = *ImGui::GetCurrentContext();
            ImGui::TextDisabled("Debug: DisabledStack=%d Focused=%d Hovered=%d CaptureMouse=%d CaptureKeyboard=%d",
                                g.DisabledStackSize,
                                ImGui::IsWindowFocused() ? 1 : 0,
                                ImGui::IsWindowHovered(ImGuiHoveredFlags_AnyWindow) ? 1 : 0,
                                io.WantCaptureMouse ? 1 : 0,
                                io.WantCaptureKeyboard ? 1 : 0);

            ImGui::Text("Place new source");
            ImGui::Separator();
            ImGui::Text("Cell: (%d, %d)",
                        app.new_source_cell_i,
                        app.new_source_cell_j);

            int field_idx = app.new_source_field;
            ImGui::Separator();
            ImGui::Text("Field:");
            ImGui::SameLine();
            ImGui::RadioButton("Ez", &field_idx, 0);
            ImGui::SameLine();
            ImGui::RadioButton("Hx", &field_idx, 1);
            ImGui::SameLine();
            ImGui::RadioButton("Hy", &field_idx, 2);
            if (field_idx < 0 || field_idx > 2) field_idx = 0;
            app.new_source_field = field_idx;

            if (ImGui::BeginTabBar("NewSourceTabs")) {
                if (ImGui::BeginTabItem("Basic")) {
                    app.new_source_tab = 0;
                    // ensure expression is ignored when using Basic tab
                    app.new_source_expr[0] = '\0';
                    const char* type_names[] = {"Continuous wave", "Gaussian pulse", "Ricker wavelet"};
                    int type_idx = app.new_source_type;
                    if (type_idx < 0 || type_idx > 2) type_idx = 0;
                    ImGui::Combo("Type", &type_idx, type_names, IM_ARRAYSIZE(type_names));
                    app.new_source_type = type_idx;

                    ImGui::SliderFloat("Amplitude A", &app.new_source_amp, 0.0f, 10.0f, "%.3f");
                    float f_ghz = app.new_source_freq_ghz;
                    if (f_ghz <= 0.0f) f_ghz = 1.0f;
                    if (ImGui::SliderFloat("Frequency f (GHz)", &f_ghz, 0.001f, 20.0f, "%.3f", ImGuiSliderFlags_Logarithmic)) {
                        if (f_ghz <= 0.0f) f_ghz = 0.001f;
                        app.new_source_freq_ghz = f_ghz;
                    }
                    ImGui::SliderFloat("Phase (deg)", &app.new_source_phase_deg, -180.0f, 180.0f, "%.1f");
                    ImGui::SliderFloat("Sigma^2 (footprint)", &app.new_source_sigma2, 0.1f, 10.0f, "%.2f");
                    ImGui::Spacing();
                    ImGui::TextDisabled("Basic parameters feed both classic CW/pulse types and the\n"
                                        "A, f parameters in expression mode.");
                    ImGui::EndTabItem();
                }
                if (ImGui::BeginTabItem("Expression")) {
                    app.new_source_tab = 1;
                    const char* tmpl_names[] = {
                        "A * sin(2*pi*f*t)",
                        "A * sin(omega*t)",
                        "Gaussian envelope",
                        "Ricker wavelet",
                        "Custom (blank)"
                    };
                    int tmpl = app.new_source_template;
                    if (tmpl < 0 || tmpl >= 5) tmpl = 0;
                    if (ImGui::Combo("Template", &tmpl, tmpl_names, IM_ARRAYSIZE(tmpl_names))) {
                        app.new_source_template = tmpl;
                        switch (tmpl) {
                            case 0:
                                std::snprintf(app.new_source_expr,
                                              sizeof(app.new_source_expr),
                                              "A * sin(2*pi*f*t)");
                                break;
                            case 1:
                                std::snprintf(app.new_source_expr,
                                              sizeof(app.new_source_expr),
                                              "A * sin(omega*t)");
                                break;
                            case 2:
                                std::snprintf(app.new_source_expr,
                                              sizeof(app.new_source_expr),
                                              "A * exp(-((t - t0)/tau)^2) * sin(2*pi*f*(t - t0))");
                                break;
                            case 3:
                                std::snprintf(app.new_source_expr,
                                              sizeof(app.new_source_expr),
                                              "A * (1 - 2*(pi*f*(t - t0))^2) * exp(-(pi*f*(t - t0))^2)");
                                break;
                            default:
                                app.new_source_expr[0] = '\0';
                                break;
                        }
                    }
                    ImGui::TextDisabled("Variables: t (s), A (amplitude), f (Hz), omega = 2*pi*f.\n"
                                        "Optional t0 and tau may be used in templates.");
                    ImGui::InputTextMultiline("##src_expr",
                                              app.new_source_expr,
                                              sizeof(app.new_source_expr),
                                              ImVec2(480.0f, 140.0f));
                    ImGui::EndTabItem();
                }
                ImGui::EndTabBar();
            }

            ImGui::Separator();
            bool want_add = false;
            bool want_cancel = false;
            if (ImGui::Button("Add", ImVec2(120.0f, 0.0f))) {
                want_add = true;
            }
            ImGui::SameLine();
            if (ImGui::Button("Cancel", ImVec2(120.0f, 0.0f))) {
                want_cancel = true;
            }

            if (want_add) {
                if (sim && wizard.cfg.source_count < MAX_SRC) {
                    int idx = wizard.cfg.source_count;
                    SourceConfigSpec* spec = &wizard.cfg.source_configs[idx];
                    spec->active = 1;
                    spec->amp = (double)app.new_source_amp;
                    spec->freq = (double)app.new_source_freq_ghz * 1e9;
                    spec->sigma2 = (double)app.new_source_sigma2;
                    int fidx = app.new_source_field;
                    if (fidx < 0 || fidx > 2) fidx = 0;
                    spec->field = (SourceFieldType)fidx;
                    bool use_expr = (app.new_source_tab == 1);

                    int ix = app.new_source_cell_i;
                    int iy = app.new_source_cell_j;
                    if (ix < 0) ix = 0;
                    if (iy < 0) iy = 0;
                    if (ix >= sim->nx) ix = sim->nx - 1;
                    if (iy >= sim->ny) iy = sim->ny - 1;
                    double nx1 = (sim->nx > 1) ? (double)(sim->nx - 1) : 1.0;
                    double ny1 = (sim->ny > 1) ? (double)(sim->ny - 1) : 1.0;
                    spec->x = (double)ix / nx1;
                    spec->y = (double)iy / ny1;

                    if (use_expr && app.new_source_expr[0] != '\0') {
                        spec->type = SRC_EXPR;
                        std::strncpy(spec->expr, app.new_source_expr, SOURCE_EXPR_MAX_LEN - 1);
                        spec->expr[SOURCE_EXPR_MAX_LEN - 1] = '\0';
                    } else {
                        int t = app.new_source_type;
                        if (t < 0 || t > (int)SRC_RICKER) t = (int)SRC_CW;
                        spec->type = (SourceType)t;
                        spec->expr[0] = '\0';
                    }

                    wizard.cfg.source_count = idx + 1;
                    double current_time = (double)sim->timestep * sim->dt;
                    apply_source_spec_to_runtime_at_time(sim, idx, spec, current_time);
                    sim->sources[idx].active = 1;
                    app.selected_source = idx;
                    app.show_sources_panel = true;
                    ui_log_add(&app,
                               "Added source #%d at cell (%d, %d)",
                               idx,
                               app.new_source_cell_i,
                               app.new_source_cell_j);
                } else {
                    ui_log_add(&app,
                               "Cannot add source: maximum number of sources (%d) reached.",
                               MAX_SRC);
                }

                app.placing_source = false;
                app.new_source_modal_open = false;
                new_source_popup_open = false;
                ui.paused = app.new_source_pause_was_paused;
                ImGui::CloseCurrentPopup();
            }

            if (want_cancel) {
                app.placing_source = false;
                app.new_source_modal_open = false;
                new_source_popup_open = false;
                ui.paused = app.new_source_pause_was_paused;
                ImGui::CloseCurrentPopup();
            }

            ImGui::PopStyleVar();
            ImGui::PopItemFlag();
            if (ImGui::IsPopupOpen("New Source", ImGuiPopupFlags_AnyPopupId)) {
                ImGui::EndPopup();
            }
        }
        if ((!popup_open_flag || !new_source_popup_open) && app.new_source_modal_open) {
            app.new_source_modal_open = false;
            app.placing_source = false;
            app.placing_block = false;
            ui.paused = app.new_source_pause_was_paused;
        }

        // -----------------------------------------------------------------
        // Toolbar: New Block modal (opened after drag)
        // -----------------------------------------------------------------
        if (app.new_block_request_open) {
            ImGui::OpenPopup("New Block");
            app.new_block_modal_open = true;
            app.new_block_request_open = false;
        }
        bool new_block_popup_open = ImGui::IsPopupOpen("New Block", ImGuiPopupFlags_AnyPopupId);
        if (new_block_popup_open) {
            ImGui::SetNextWindowSize(ImVec2(420.0f, 0.0f), ImGuiCond_FirstUseEver);
        }
        bool block_popup_flag = true;
        if (ImGui::BeginPopupModal("New Block",
                                   &block_popup_flag,
                                   ImGuiWindowFlags_AlwaysAutoResize |
                                   ImGuiWindowFlags_NoSavedSettings)) {
            float x0 = std::min(app.new_block_x0, app.new_block_x1);
            float x1 = std::max(app.new_block_x0, app.new_block_x1);
            float y0 = std::min(app.new_block_y0, app.new_block_y1);
            float y1 = std::max(app.new_block_y0, app.new_block_y1);
            ImGui::Text("Bounds (norm): x=%.3f..%.3f  y=%.3f..%.3f", x0, x1, y0, y1);
            ImGui::Separator();
            const char* block_types[] = {"Dielectric", "PEC", "PMC"};
            int type_idx = app.new_block_tag;
            if (type_idx < 0 || type_idx > 2) type_idx = 0;
            if (ImGui::Combo("Type", &type_idx, block_types, IM_ARRAYSIZE(block_types))) {
                app.new_block_tag = type_idx;
            }
            if (app.new_block_tag == 0) {
                ImGui::InputFloat("Epsr", &app.new_block_epsr, 0.1f, 1.0f, "%.3f");
                if (app.new_block_epsr < 1.0f) app.new_block_epsr = 1.0f;
                ImGui::InputFloat("Sigma", &app.new_block_sigma, 0.0f, 0.1f, "%.4g");
                if (app.new_block_sigma < 0.0f) app.new_block_sigma = 0.0f;
            } else {
                ImGui::TextDisabled("Conductors ignore epsr/sigma inputs.");
            }
            ImGui::Separator();
            bool add_block = false;
            bool cancel_block = false;
            if (ImGui::Button("Add", ImVec2(120.0f, 0.0f))) add_block = true;
            ImGui::SameLine();
            if (ImGui::Button("Cancel", ImVec2(120.0f, 0.0f))) cancel_block = true;

            if (add_block) {
                if (wizard.cfg.material_rect_count < CONFIG_MAX_MATERIAL_RECTS) {
                    int idx = wizard.cfg.material_rect_count;
                    MaterialRectSpec& r = wizard.cfg.material_rects[idx];
                    r.x0 = x0;
                    r.y0 = y0;
                    r.x1 = x1;
                    r.y1 = y1;
                    if (app.new_block_tag == 1) {
                        r.tag = 1; // PEC
                        r.epsr = 1.0;
                        r.sigma = 1e7;
                    } else if (app.new_block_tag == 2) {
                        r.tag = 2; // PMC
                        r.epsr = 1.0;
                        r.sigma = 0.0;
                    } else {
                        r.tag = 0;
                        r.epsr = app.new_block_epsr;
                        r.sigma = app.new_block_sigma;
                    }
                    wizard.cfg.material_rect_count = idx + 1;
                    apply_wizard_materials_to_sim(wizard, &ui.bootstrap, sim);
                    app.selected_block = idx;
                    ui_log_add(&app, "Added block #%d", idx);
                } else {
                    ui_log_add(&app, "Max blocks reached (%d)", CONFIG_MAX_MATERIAL_RECTS);
                }
                app.new_block_modal_open = false;
                ImGui::CloseCurrentPopup();
            }
            if (cancel_block) {
                app.new_block_modal_open = false;
                ImGui::CloseCurrentPopup();
            }
            if (ImGui::IsPopupOpen("New Block", ImGuiPopupFlags_AnyPopupId)) {
                ImGui::EndPopup();
            }
        }
        if ((!block_popup_flag || !new_block_popup_open) && app.new_block_modal_open) {
            app.new_block_modal_open = false;
        }

        ImGui::Render();
        ImGui_ImplSDLRenderer2_RenderDrawData(ImGui::GetDrawData(), render->renderer);
        if (app.composer_request_animation) {
            bool ok = export_composer_animation(&app, render, sim, &ui.scope, app.composer_request_page, false);
            if (!ok) {
                std::snprintf(app.composer_status,
                              sizeof(app.composer_status),
                              "Animation export failed (page %d)",
                              app.composer_request_page + 1);
                ui_log_add(&app, "Composer animation export failed for page %d", app.composer_request_page + 1);
            }
            app.composer_request_animation = false;
        } else if (app.composer_request_export) {
            bool ok = export_composer_page(&app, render, sim, &ui.scope, app.composer_request_page);
            if (!ok) {
                std::snprintf(app.composer_status,
                              sizeof(app.composer_status),
                              "Export failed (page %d)",
                              app.composer_request_page + 1);
                ui_log_add(&app, "Composer export failed for page %d", app.composer_request_page + 1);
            }
            app.composer_request_export = false;
        }
        if (app.composer_request_export_all) {
            for (int pi = 0; pi < (int)app.composer_pages.size(); ++pi) {
                bool ok = export_composer_page(&app, render, sim, &ui.scope, pi);
                if (!ok) {
                    ui_log_add(&app, "Composer export failed for page %d", pi + 1);
                }
            }
            std::snprintf(app.composer_status,
                          sizeof(app.composer_status),
                          "Exported all pages (%zu)",
                          app.composer_pages.size());
            app.composer_request_export_all = false;
        }

        SDL_RenderPresent(render->renderer);
        SDL_Delay(UI_DELAY_MS);
    }

    shutdown_session(ui);
    return 0;
}
