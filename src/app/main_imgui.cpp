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
#include "imgui/layout_theme.h"
#include "imgui/materials_panel.h"
#include "imgui/measurements.h"
#include "imgui/panels.h"
#include "imgui/png_writer.h"
#include "imgui/scope_panel.h"
#include "imgui/simulation_session.h"
#include "imgui/sources_panel.h"
#include "imgui/sparameters.h"
#include "imgui/viewport.h"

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
        SDL_Event e;
        while (SDL_PollEvent(&e)) {
            ImGui_ImplSDL2_ProcessEvent(&e);
            if (e.type == SDL_QUIT) {
                ui.running = false;
            } else if (e.type == SDL_WINDOWEVENT) {
                if (e.window.event == SDL_WINDOWEVENT_RESIZED ||
                    e.window.event == SDL_WINDOWEVENT_SIZE_CHANGED) {
                    int new_w = e.window.data1;
                    int new_h = e.window.data2;
                    if (new_w < kMinWindowWidth) new_w = kMinWindowWidth;
                    if (new_h < kMinWindowHeight) new_h = kMinWindowHeight;
                    app.window_width = new_w;
                    app.window_height = new_h;
                    ui.width = new_w;
                    ui.height = new_h;
                } else if (e.window.event == SDL_WINDOWEVENT_MAXIMIZED ||
                           e.window.event == SDL_WINDOWEVENT_RESTORED) {
                    SDL_GetWindowSize(render->window, &ui.width, &ui.height);
                    app.window_width = ui.width;
                    app.window_height = ui.height;
                }
            } else if (e.type == SDL_MOUSEWHEEL) {
                // Zoom with wheel on the hovered viewport (per-viewport).
                int mx, my;
                SDL_GetMouseState(&mx, &my);
                bool over_toolbar = false;
                if (app.toolbar_valid) {
                    float tx0 = app.toolbar_screen_min.x;
                    float ty0 = app.toolbar_screen_min.y;
                    float tx1 = tx0 + app.toolbar_screen_size.x;
                    float ty1 = ty0 + app.toolbar_screen_size.y;
                    over_toolbar = ((float)mx >= tx0 && (float)mx <= tx1 &&
                                    (float)my >= ty0 && (float)my <= ty1);
                }
                int hit = (app.viewport_valid && sim) ? get_viewport_at_mouse(app, mx, my) : -1;
                if (hit >= 0 && !over_toolbar) {
                    app.active_viewport_idx = hit;
                    ViewportInstance* vp = ensure_active_viewport(&app);
                    if (vp && vp->valid) {
                        float local_x = (float)mx - (app.viewport_pos.x + vp->pos.x);
                        float local_y = (float)my - (app.viewport_pos.y + vp->pos.y);
                        if (local_x >= 0.0f && local_y >= 0.0f &&
                            local_x < vp->size.x && local_y < vp->size.y) {
                            int active_scale = (int)std::lround(vp->zoom);
                            if (active_scale < 1) active_scale = 1;
                            float steps = (float)e.wheel.y;
                            if (steps == 0.0f && e.wheel.preciseY != 0.0f) {
                                steps = (float)e.wheel.preciseY;
                            }
                            if (steps != 0.0f) {
                                float base = (steps > 0.0f) ? 1.1f : 0.9f;
                                float mult = std::pow(base, std::fabs(steps));
                                apply_zoom_at_point(vp,
                                                    render,
                                                    sim,
                                                    &active_scale,
                                                    local_x,
                                                    local_y,
                                                    mult,
                                                    true);
                                sync_zoom_from(&app, *vp);
                                ui.scale = active_scale;
                                show_zoom_hud(&app, vp->zoom);
                            }
                        }
                    }
                    continue;
                }
                if (io.WantCaptureMouse) continue;
            } else if (e.type == SDL_KEYDOWN) {
                SDL_Keycode key = e.key.keysym.sym;

                // ============================================================
                // GLOBAL SHORTCUTS - Always work, regardless of ImGui focus
                // ============================================================
                bool handled_globally = false;

                switch (key) {
                    case SDLK_ESCAPE:
                        if (app.new_source_modal_open) {
                            // Let ImGui handle closing the popup; don't quit the app.
                            handled_globally = true;
                        } else if (app.placing_source) {
                            app.placing_source = false;
                            ui_log_add(&app, "Source tool: cancelled.");
                            handled_globally = true;
                        } else if (app.placing_block) {
                            app.placing_block = false;
                            app.block_first_set = false;
                            ui_log_add(&app, "Block tool: cancelled.");
                            handled_globally = true;
                        } else if (app.composer_pick_region_active) {
                            app.composer_pick_region_active = false;
                            app.composer_pick_region_dragging = false;
                            app.pick_region_active = false;
                            ui_log_add(&app, "Region tool: cancelled.");
                            handled_globally = true;
                        } else if (app.area_mode) {
                            app.area_mode = false;
                            app.current_area.vertices.clear();
                            app.current_area.closed = false;
                            ui_log_add(&app, "Area tool: cancelled");
                            handled_globally = true;
                        } else {
                            ui.running = false;
                            handled_globally = true;
                        }
                        break;
                    case SDLK_q:
                        ui.running = false;
                        handled_globally = true;
                        break;

                    case SDLK_F1:
                        ui.show_help_overlay = !ui.show_help_overlay;
                        handled_globally = true;
                        break;

                    case SDLK_F2:
                        ui.current_layout = LAYOUT_BEGINNER;
                        ui.layout_dirty = true;
                        ui_log_add(&app, "Layout: Beginner");
                        handled_globally = true;
                        break;

                    case SDLK_F3:
                        ui.current_layout = LAYOUT_POWER_USER;
                        ui.layout_dirty = true;
                        ui_log_add(&app, "Layout: Power User");
                        handled_globally = true;
                        break;

                    case SDLK_F4:
                        ui.current_layout = LAYOUT_ANALYSIS;
                        ui.layout_dirty = true;
                        ui_log_add(&app, "Layout: Analysis");
                        handled_globally = true;
                        break;

                    case SDLK_F7:
                        ui.current_layout = LAYOUT_CANVAS_FIRST;
                        ui.layout_dirty = true;
                        ui_log_add(&app, "Layout: Canvas First");
                        handled_globally = true;
                        break;

                    case SDLK_1:
                    case SDLK_KP_1:
                        if (SDL_GetModState() & KMOD_ALT) {
                            app.viewport_layout = VIEWPORT_SINGLE;
                            ui_log_add(&app, "Layout: Single viewport");
                            handled_globally = true;
                        }
                        break;
                    case SDLK_2:
                    case SDLK_KP_2:
                        if (SDL_GetModState() & KMOD_ALT) {
                            app.viewport_layout = VIEWPORT_HORIZONTAL;
                            ui_log_add(&app, "Layout: Horizontal split");
                            handled_globally = true;
                        }
                        break;
                    case SDLK_3:
                    case SDLK_KP_3:
                        if (SDL_GetModState() & KMOD_ALT) {
                            app.viewport_layout = VIEWPORT_VERTICAL;
                            ui_log_add(&app, "Layout: Vertical split");
                            handled_globally = true;
                        }
                        break;
                    case SDLK_4:
                    case SDLK_KP_4:
                        if (SDL_GetModState() & KMOD_ALT) {
                            app.viewport_layout = VIEWPORT_QUAD;
                            ui_log_add(&app, "Layout: Quad view");
                            handled_globally = true;
                        }
                        break;

                    case SDLK_F5: {
                        // Load waveguide preset
                        SimulationConfig cfg = SIM_CONFIG_DEFAULTS;
                        char errbuf[256];
                        if (config_loader_parse_file("configs/waveguide.json",
                                                     &cfg,
                                                     errbuf,
                                                     sizeof(errbuf))) {
                            if (rebootstrap_simulation(&cfg, &ui.bootstrap, &sim, &ui.scope, ui.scale)) {
                                wizard_init_from_config(wizard, &cfg);
                                for (int i = 0; i < 4; ++i) {
                                    app.viewports[i].zoom = kDefaultViewportZoom;
                                    app.viewports[i].pan_x = 0.0f;
                                    app.viewports[i].pan_y = 0.0f;
                                }
                                ui.scale = (int)std::lround(kDefaultViewportZoom);
                                if (ui.scale < 1) ui.scale = 1;
                                render->scale = ui.scale;

                                // Resize window to match new grid
                                ui.width = sim->nx * ui.scale;
                                ui.height = sim->ny * ui.scale;
                                if (ui.width < kMinWindowWidth) ui.width = kMinWindowWidth;
                                if (ui.height < kMinWindowHeight) ui.height = kMinWindowHeight;
                                SDL_SetWindowSize(render->window, ui.width, ui.height);
                                app.window_width = ui.width;
                                app.window_height = ui.height;

                                // Reset visualization scaling
                                ui.vmax_smooth = sim->step_Ez_absmax;
                                if (ui.vmax_smooth <= 0.0) ui.vmax_smooth = 1.0;
                                ui.scope_vmax = 1.0;
                                ui.auto_rescale = true;
                                ui.hold_color = false;
                                ui.hold_scope = false;

                                ui_log_add(&app, "Loaded: waveguide.json");
                            } else {
                                ui_log_add(&app, "Failed to load: waveguide.json");
                            }
                        } else {
                            ui_log_add(&app, "Failed to parse: waveguide.json");
                        }
                        handled_globally = true;
                        break;
                    }

                    case SDLK_F6: {
                        // Load CPW filter preset
                        SimulationConfig cfg = SIM_CONFIG_DEFAULTS;
                        char errbuf[256];
                        if (config_loader_parse_file("configs/cpw_filter.json",
                                                     &cfg,
                                                     errbuf,
                                                     sizeof(errbuf))) {
                            if (rebootstrap_simulation(&cfg, &ui.bootstrap, &sim, &ui.scope, ui.scale)) {
                                wizard_init_from_config(wizard, &cfg);
                                for (int i = 0; i < 4; ++i) {
                                    app.viewports[i].zoom = kDefaultViewportZoom;
                                    app.viewports[i].pan_x = 0.0f;
                                    app.viewports[i].pan_y = 0.0f;
                                }
                                ui.scale = (int)std::lround(kDefaultViewportZoom);
                                if (ui.scale < 1) ui.scale = 1;
                                render->scale = ui.scale;

                                // Resize window to match new grid
                                ui.width = sim->nx * ui.scale;
                                ui.height = sim->ny * ui.scale;
                                if (ui.width < kMinWindowWidth) ui.width = kMinWindowWidth;
                                if (ui.height < kMinWindowHeight) ui.height = kMinWindowHeight;
                                SDL_SetWindowSize(render->window, ui.width, ui.height);
                                app.window_width = ui.width;
                                app.window_height = ui.height;

                                // Reset visualization scaling
                                ui.vmax_smooth = sim->step_Ez_absmax;
                                if (ui.vmax_smooth <= 0.0) ui.vmax_smooth = 1.0;
                                ui.scope_vmax = 1.0;
                                ui.auto_rescale = true;
                                ui.hold_color = false;
                                ui.hold_scope = false;

                                ui_log_add(&app, "Loaded: cpw_filter.json");
                            } else {
                                ui_log_add(&app, "Failed to load: cpw_filter.json");
                            }
                        } else {
                            ui_log_add(&app, "Failed to parse: cpw_filter.json");
                        }
                        handled_globally = true;
                        break;
                    }

                    default:
                        break;
                }

                // ============================================================
                // Handle Ctrl+S (also global)
                // ============================================================
                if (!handled_globally &&
                    (SDL_GetModState() & KMOD_CTRL) &&
                    key == SDLK_s) {
                    sync_sim_to_wizard_config(sim, &wizard);
                    const char* save_path = "configs/saved_config.json";
                    if (save_config_json(save_path, &wizard.cfg)) {
                        ui_log_add(&app, "Configuration saved: %s", save_path);
                    } else {
                        ui_log_add(&app, "Failed to save configuration");
                    }
                    handled_globally = true;
                }

                // ============================================================
                // CONTEXT SHORTCUTS - Only work when ImGui doesn't want keyboard
                // ============================================================
                if (!handled_globally && !io.WantCaptureKeyboard) {
                    SDL_Keymod mod = SDL_GetModState();
                    ViewportInstance* active_vp = ensure_active_viewport(&app);
                    int active_scale = active_vp ? (int)std::lround(active_vp->zoom) : ui.scale;
                    if (active_scale < 1) active_scale = 1;
                    switch (key) {
                        case SDLK_EQUALS:
                        case SDLK_KP_PLUS:
                            if (mod & KMOD_CTRL) {
                                if (app.viewport_valid && sim && active_vp) {
                                    float focus_x = active_vp->size.x * 0.5f;
                                    float focus_y = active_vp->size.y * 0.5f;
                                    apply_zoom_at_point(active_vp,
                                                        render,
                                                        sim,
                                                        &active_scale,
                                                        focus_x,
                                                        focus_y,
                                                        1.2f,
                                                        false);
                                    sync_zoom_from(&app, *active_vp);
                                    ui.scale = active_scale;
                                    show_zoom_hud(&app, active_vp->zoom);
                                }
                                break;
                            }
                            break;

                        case SDLK_MINUS:
                        case SDLK_KP_MINUS:
                            if (mod & KMOD_CTRL) {
                                if (app.viewport_valid && sim && active_vp) {
                                    float focus_x = active_vp->size.x * 0.5f;
                                    float focus_y = active_vp->size.y * 0.5f;
                                    apply_zoom_at_point(active_vp,
                                                        render,
                                                        sim,
                                                        &active_scale,
                                                        focus_x,
                                                        focus_y,
                                                        0.8f,
                                                        false);
                                    sync_zoom_from(&app, *active_vp);
                                    ui.scale = active_scale;
                                    show_zoom_hud(&app, active_vp->zoom);
                                }
                                break;
                            }
                            break;

                        case SDLK_LEFT:
                            if (app.viewport_valid && sim && active_vp) {
                                float pan_step = (mod & KMOD_SHIFT) ? 50.0f : 10.0f;
                                active_vp->pan_x += pan_step;
                                clamp_pan_offset(active_vp, sim, active_scale);
                                sync_pan_from(&app, *active_vp);
                                show_pan_hud(&app, *active_vp);
                            }
                            break;
                        case SDLK_RIGHT:
                            if (app.viewport_valid && sim && active_vp) {
                                float pan_step = (mod & KMOD_SHIFT) ? 50.0f : 10.0f;
                                active_vp->pan_x -= pan_step;
                                clamp_pan_offset(active_vp, sim, active_scale);
                                sync_pan_from(&app, *active_vp);
                                show_pan_hud(&app, *active_vp);
                            }
                            break;
                        case SDLK_UP:
                            if (app.viewport_valid && sim && active_vp) {
                                float pan_step = (mod & KMOD_SHIFT) ? 50.0f : 10.0f;
                                active_vp->pan_y += pan_step;
                                clamp_pan_offset(active_vp, sim, active_scale);
                                sync_pan_from(&app, *active_vp);
                                show_pan_hud(&app, *active_vp);
                            }
                            break;
                        case SDLK_DOWN:
                            if (app.viewport_valid && sim && active_vp) {
                                float pan_step = (mod & KMOD_SHIFT) ? 50.0f : 10.0f;
                                active_vp->pan_y -= pan_step;
                                clamp_pan_offset(active_vp, sim, active_scale);
                                sync_pan_from(&app, *active_vp);
                                show_pan_hud(&app, *active_vp);
                            }
                            break;

                        case SDLK_0:
                        case SDLK_HOME:
                            if ((mod & KMOD_CTRL) || key == SDLK_HOME) {
                                if (app.viewport_valid && sim && active_vp) {
                                    for (int i = 0; i < 4; ++i) {
                                        if (!app.viewports[i].valid) continue;
                                        int tmp_scale = (int)std::lround(kDefaultViewportZoom);
                                        if (tmp_scale < 1) tmp_scale = 1;
                                        reset_view_transform(&app.viewports[i],
                                                             render,
                                                             sim,
                                                             &tmp_scale,
                                                             kDefaultViewportZoom);
                                    }
                                    active_scale = (int)std::lround(kDefaultViewportZoom);
                                    if (active_scale < 1) active_scale = 1;
                                    ui.scale = active_scale;
                                    app.hud_zoom_value = kDefaultViewportZoom;
                                    app.hud_pan_value = ImVec2(0.0f, 0.0f);
                                    app.hud_zoom_timer = 1.0f;
                                    app.hud_pan_timer = 1.0f;
                                }
                                break;
                            }
                            break;

                        // Simulation controls
                        case SDLK_SPACE:
                            ui.paused = !ui.paused;
                            break;

                        // Source toggles
                        case SDLK_1:
                            if (MAX_SRC > 0) toggle_source_active(sim, &wizard, 0);
                            break;
                        case SDLK_2:
                            if (MAX_SRC > 1) toggle_source_active(sim, &wizard, 1);
                            break;
                        case SDLK_3:
                            if (MAX_SRC > 2) toggle_source_active(sim, &wizard, 2);
                            break;

                        // Delete selected source
                        case SDLK_DELETE:
                        case SDLK_BACKSPACE:
                            if (app.selected_source >= 0 && app.selected_source < wizard.cfg.source_count) {
                                delete_source_at(&wizard, sim, &app, app.selected_source);
                                int count = wizard.cfg.source_count;
                                if (count <= 0) {
                                    app.selected_source = -1;
                                } else if (app.selected_source >= count) {
                                    app.selected_source = count - 1;
                                }
                            }
                            break;

                        // Source type cycling
                        case SDLK_t:
                            if (mod & KMOD_SHIFT) {
                                if (app.viewport_valid) {
                                    int mx, my;
                                    SDL_GetMouseState(&mx, &my);
                                    int hit = get_viewport_at_mouse(app, mx, my);
                                    if (hit >= 0) app.active_viewport_idx = hit;
                                    ViewportInstance* vp = ensure_active_viewport(&app);
                                    if (vp) {
                                        int scale_local = (int)std::lround(vp->zoom);
                                        if (scale_local < 1) scale_local = 1;
                                        float local_x = (float)mx - (app.viewport_pos.x + vp->pos.x);
                                        float local_y = (float)my - (app.viewport_pos.y + vp->pos.y);
                                        ImVec2 offset = compute_viewport_offset(*vp, sim, scale_local);
                                        float fx = local_x - offset.x;
                                        float fy = local_y - offset.y;
                                        int ix = (int)(fx / (float)scale_local);
                                        int iy = (int)(fy / (float)scale_local);
                                        if (ix >= 0 && iy >= 0 && ix < sim->nx && iy < sim->ny) {
                                            app.annotation_mode = true;
                                            std::snprintf(app.temp_annotation.text,
                                                          sizeof(app.temp_annotation.text),
                                                          "Note (%d,%d)",
                                                          ix,
                                                          iy);
                                            app.temp_annotation.text[sizeof(app.temp_annotation.text) - 1] = '\0';
                                            app.temp_annotation.grid_pos = ImVec2((float)ix, (float)iy);
                                            app.temp_annotation.visible = true;
                                            app.temp_annotation.font_size = 14.0f;
                                            ui_log_add(&app,
                                                       "Annotation: set at (%d, %d)",
                                                       ix,
                                                       iy);
                                        }
                                    }
                                }
                                break;
                            }
                            sources_cycle_type(sim->sources);
                            fdtd_clear_fields(sim);
                            scope_clear(&ui.scope);
                            ui_log_add(&app, "Cycled source type");
                            break;
                        case SDLK_f:
                            sources_cycle_type(sim->sources);
                            fdtd_clear_fields(sim);
                            scope_clear(&ui.scope);
                            ui_log_add(&app, "Cycled source type");
                            break;

                        // Simulation controls
                        case SDLK_r:
                            if (mod & KMOD_CTRL) {
                                fdtd_reset(sim);
                                scope_clear(&ui.scope);
                                reapply_all_sources(sim, &wizard);
                                ui_log_add(&app, "Simulation reset");
                            } else {
                                app.ruler_mode = !app.ruler_mode;
                                app.ruler_first_point_set = false;
                                ui_log_add(&app, "Ruler tool: %s",
                                           app.ruler_mode ? "ON (click two points)" : "OFF");
                            }
                            break;
                        case SDLK_c:
                            fdtd_clear_fields(sim);
                            scope_clear(&ui.scope);
                            reapply_all_sources(sim, &wizard);
                            ui_log_add(&app, "Fields cleared");
                            break;

                        // Auto-rescale modes
                        case SDLK_a:
                            if (mod & KMOD_SHIFT) {
                                app.area_mode = !app.area_mode;
                                app.current_area.vertices.clear();
                                app.current_area.closed = false;
                                if (app.area_mode) {
                                    ui_log_add(&app, "Area tool: click vertices, right-click to close");
                                } else {
                                    ui_log_add(&app, "Area tool: OFF");
                                }
                            } else {
                                ui.auto_rescale = true;
                                ui.hold_color = false;
                                ui.hold_scope = false;
                                ui_log_add(&app, "Rescale mode: Auto (A)");
                            }
                            break;
                        case SDLK_h:
                            ui.auto_rescale = false;
                            ui.hold_color = true;
                            ui.hold_scope = false;
                            ui_log_add(&app, "Rescale mode: Hold Color (H)");
                            break;
                        case SDLK_j:
                            ui.auto_rescale = false;
                            ui.hold_color = false;
                            ui.hold_scope = true;
                            ui_log_add(&app, "Rescale mode: Hold Scope (J)");
                            break;
                        case SDLK_l:
                            ui.auto_rescale = false;
                            ui.hold_color = false;
                            ui.hold_scope = false;
                            ui_log_add(&app, "Rescale mode: Manual (L)");
                            break;

                        // Boundary controls
                        case SDLK_y: {
                            BoundaryType type = boundary_get_type(sim);
                            type = (type == BOUNDARY_CPML) ? BOUNDARY_MUR : BOUNDARY_CPML;
                            boundary_set_type(sim, type);
                            if (boundary_is_cpml_enabled(sim)) {
                                cpml_build_coeffs(sim);
                                cpml_zero_psi(sim);
                            }
                            const char* name = (type == BOUNDARY_CPML) ? "CPML" : "Mur";
                            ui_log_add(&app, "Boundary: %s", name);
                            break;
                        }
                        case SDLK_7:
                        case SDLK_8:
                        case SDLK_9: {
                            int idx = (key == SDLK_7) ? 0 : (key == SDLK_8) ? 1 : 2;
                            boundary_set_type(sim, BOUNDARY_CPML);
                            cpml_apply_preset(sim, idx);
                            if (boundary_is_cpml_enabled(sim)) {
                                cpml_zero_psi(sim);
                            }
                            fdtd_clear_fields(sim);
                            scope_clear(&ui.scope);
                            ui_log_add(&app, "CPML preset %d applied", idx + 1);
                            break;
                        }

                        // S-parameter ports
                        case SDLK_s:
                            sim->ports_on = !sim->ports_on;
                            ui_log_add(&app, "Ports: %s", sim->ports_on ? "ON" : "OFF");
                            break;

                        // Material painting mode
                        case SDLK_m:
                        case SDLK_u:
                            ui.paint_mode = !ui.paint_mode;
                            ui_log_add(&app, "Paint mode: %s", ui.paint_mode ? "ON" : "OFF");
                            break;
                        case SDLK_i:
                            if (ui.paint_mode && ui.paint_material_id < 0) {
                                ui.paint_material_type = (ui.paint_material_type + 1) % 3;
                                const char* mlabel = (ui.paint_material_type == 0)
                                                         ? "PEC"
                                                         : (ui.paint_material_type == 1) ? "PMC"
                                                                                      : "Dielectric";
                                ui_log_add(&app, "Paint type: %s (legacy mode)", mlabel);
                            }
                            break;
                        case SDLK_o:
                            if (ui.paint_mode && ui.paint_material_type == 2 && ui.paint_material_id < 0) {
                                ui.paint_epsilon -= 0.5;
                                if (ui.paint_epsilon < 1.0) ui.paint_epsilon = 1.0;
                                ui_log_add(&app, "Paint epsilon: %.1f", ui.paint_epsilon);
                            }
                            break;
                        case SDLK_p:
                            if (ui.paint_mode && ui.paint_material_type == 2 && ui.paint_material_id < 0) {
                                ui.paint_epsilon += 0.5;
                                if (ui.paint_epsilon > 20.0) ui.paint_epsilon = 20.0;
                                ui_log_add(&app, "Paint epsilon: %.1f", ui.paint_epsilon);
                            }
                            break;

                        // Visual controls
                        case SDLK_b:
                            ui.current_theme = (ThemePreset)(((int)ui.current_theme + 1) % 4);
                            refresh_theme(ui);
                            ui_log_add(&app, "Theme: %s", theme_preset_name(ui.current_theme));
                            break;
                        case SDLK_k: {
                            int shift = (SDL_GetModState() & KMOD_SHIFT) ? -1 : 1;
                            ui.current_colormap =
                                (ui.current_colormap + shift + kColormapCount) % kColormapCount;
                            ui_render_set_colormap((ColorMapMode)ui.current_colormap);
                            ui_log_add(&app, "Colormap: %s",
                                       kColormapNames[ui.current_colormap]);
                            break;
                        }
                        case SDLK_v: {
                            int shift = (SDL_GetModState() & KMOD_SHIFT) ? -1 : 1;
                            ui.current_accent =
                                (ui.current_accent + shift + 6) % 6;
                            app.accent_color = accent_from_palette(ui.current_accent);
                            refresh_theme(ui);
                            ui_log_add(&app, "Accent: %s", ACCENT_NAMES[ui.current_accent]);
                            break;
                        }

                        // Grid overlay
                        case SDLK_g:
                            app.show_grid_overlay = !app.show_grid_overlay;
                            ui_log_add(&app, "Grid overlay: %s",
                                       app.show_grid_overlay ? "ON" : "OFF");
                            break;
                        case SDLK_e: {
                            app.visualization_mode = (app.visualization_mode + 1) % 3;
                            const char* mode_names[] = {"Field", "Material", "Overlay"};
                            int vm = app.visualization_mode;
                            if (vm < 0 || vm > 2) vm = 0;
                            ui_log_add(&app, "View mode: %s", mode_names[vm]);
                            break;
                        }

                        case SDLK_KP_1:
                        case SDLK_KP_2:
                        case SDLK_KP_3:
                        case SDLK_KP_4:
                        case SDLK_KP_5:
                        case SDLK_KP_6:
                        case SDLK_KP_7:
                        case SDLK_KP_8:
                            if (ui.paint_mode) {
                                int idx = key - SDLK_KP_1;
                                const Material* mat = material_library_get_by_index(idx);
                                if (mat) {
                                    ui.paint_material_id = mat->id;
                                    app.paint_material_id = ui.paint_material_id;
                                    ui_log_add(&app, "Paint material: %s", mat->name);
                                }
                            }
                            break;

                        default:
                            break;
                    }
                }
            } else if (e.type == SDL_MOUSEBUTTONDOWN && e.button.button == SDL_BUTTON_MIDDLE) {
                if (!app.viewport_valid || !sim || io.WantCaptureMouse) {
                    continue;
                }
                int mx = e.button.x;
                int my = e.button.y;
                if (app.toolbar_valid) {
                    float tx0 = app.toolbar_screen_min.x;
                    float ty0 = app.toolbar_screen_min.y;
                    float tx1 = tx0 + app.toolbar_screen_size.x;
                    float ty1 = ty0 + app.toolbar_screen_size.y;
                    if ((float)mx >= tx0 && (float)mx <= tx1 &&
                        (float)my >= ty0 && (float)my <= ty1) {
                        continue;
                    }
                }
                int hit = get_viewport_at_mouse(app, mx, my);
                if (hit < 0) continue;
                app.active_viewport_idx = hit;
                ViewportInstance* vp = ensure_active_viewport(&app);
                if (!vp) continue;
                float local_x = (float)mx - (app.viewport_pos.x + vp->pos.x);
                float local_y = (float)my - (app.viewport_pos.y + vp->pos.y);
                if (local_x >= 0.0f && local_y >= 0.0f &&
                    local_x < vp->size.x && local_y < vp->size.y) {
                    app.viewport_panning = true;
                    ui.panning_viewport_idx = app.active_viewport_idx;
                    app.pan_start_mouse = ImVec2((float)mx, (float)my);
                    app.pan_start_offset = ImVec2(vp->pan_x, vp->pan_y);
                }
            } else if (e.type == SDL_MOUSEBUTTONDOWN && e.button.button == SDL_BUTTON_RIGHT) {
                SDL_Keymod btn_mod = SDL_GetModState();
                if (!app.viewport_valid || !sim) {
                    continue;
                }
                if (app.toolbar_valid) {
                    int mx = e.button.x;
                    int my = e.button.y;
                    float tx0 = app.toolbar_screen_min.x;
                    float ty0 = app.toolbar_screen_min.y;
                    float tx1 = tx0 + app.toolbar_screen_size.x;
                    float ty1 = ty0 + app.toolbar_screen_size.y;
                    if ((float)mx >= tx0 && (float)mx <= tx1 &&
                        (float)my >= ty0 && (float)my <= ty1) {
                        continue;  // Let ImGui handle toolbar interactions
                    }
                }
                if (btn_mod & KMOD_SHIFT) {
                    int mx = e.button.x;
                    int my = e.button.y;
                    int hit = get_viewport_at_mouse(app, mx, my);
                    if (hit >= 0) app.active_viewport_idx = hit;
                    ViewportInstance* vp = ensure_active_viewport(&app);
                    if (!vp) continue;
                    float local_x = (float)mx - (app.viewport_pos.x + vp->pos.x);
                    float local_y = (float)my - (app.viewport_pos.y + vp->pos.y);
                    if (local_x >= 0.0f && local_y >= 0.0f &&
                        local_x < vp->size.x && local_y < vp->size.y) {
                        ui.shift_right_panning = true;
                        app.viewport_panning = true;
                        ui.panning_viewport_idx = app.active_viewport_idx;
                        app.pan_start_mouse = ImVec2((float)mx, (float)my);
                        app.pan_start_offset = ImVec2(vp->pan_x, vp->pan_y);
                    }
                } else {
                    int mx = e.button.x;
                    int my = e.button.y;
                    int hit = get_viewport_at_mouse(app, mx, my);
                    if (hit >= 0) app.active_viewport_idx = hit;
                    ViewportInstance* vp = ensure_active_viewport(&app);
                    if (!vp) continue;
                    int scale_local = (int)std::lround(vp->zoom);
                    if (scale_local < 1) scale_local = 1;
                    float local_x = (float)mx - (app.viewport_pos.x + vp->pos.x);
                    float local_y = (float)my - (app.viewport_pos.y + vp->pos.y);
                    if (local_x >= 0.0f && local_y >= 0.0f &&
                        local_x < vp->size.x && local_y < vp->size.y) {
                        ImVec2 viewport_offset = compute_viewport_offset(*vp, sim, scale_local);
                        float field_x = local_x - viewport_offset.x;
                        float field_y = local_y - viewport_offset.y;
                        int ix = (int)(field_x / (float)scale_local);
                        int iy = (int)(field_y / (float)scale_local);
                        if (ix >= 0 && iy >= 0 && ix < sim->nx && iy < sim->ny) {
                            if (app.area_mode) {
                                if (app.current_area.vertices.size() >= 3) {
                                    close_area_measurement(&app, sim);
                                } else {
                                    ui_log_add(&app, "Area tool: need at least 3 vertices to finish");
                                }
                                continue;
                            }
                            app.show_context_menu = true;
                            app.context_menu_pos = ImVec2((float)mx, (float)my);
                            app.context_menu_cell_i = ix;
                            app.context_menu_cell_j = iy;
                        }
                    }
                }
            } else if (e.type == SDL_MOUSEBUTTONDOWN && e.button.button == SDL_BUTTON_LEFT) {
                if (!app.viewport_valid) {
                    continue;
                }
                if (SDL_GetModState() & KMOD_ALT) {
                    int mx = e.button.x;
                    int my = e.button.y;
                    int hit = get_viewport_at_mouse(app, mx, my);
                    if (hit < 0) continue;
                    app.active_viewport_idx = hit;
                    ViewportInstance* vp = ensure_active_viewport(&app);
                    if (!vp) continue;
                    float local_x = (float)mx - (app.viewport_pos.x + vp->pos.x);
                    float local_y = (float)my - (app.viewport_pos.y + vp->pos.y);
                    if (local_x >= 0.0f && local_y >= 0.0f &&
                        local_x < vp->size.x && local_y < vp->size.y) {
                        app.viewport_panning = true;
                        ui.panning_viewport_idx = app.active_viewport_idx;
                        app.pan_start_mouse = ImVec2((float)mx, (float)my);
                        app.pan_start_offset = ImVec2(vp->pan_x, vp->pan_y);
                        continue;
                    }
                }

                int mx = e.button.x;
                int my = e.button.y;
                if (app.toolbar_valid) {
                    float tx0 = app.toolbar_screen_min.x;
                    float ty0 = app.toolbar_screen_min.y;
                    float tx1 = tx0 + app.toolbar_screen_size.x;
                    float ty1 = ty0 + app.toolbar_screen_size.y;
                    if ((float)mx >= tx0 && (float)mx <= tx1 &&
                        (float)my >= ty0 && (float)my <= ty1) {
                        continue;  // Ignore clicks on the viewport toolbar
                    }
                }
                int hit = get_viewport_at_mouse(app, mx, my);
                if (hit < 0) continue;
                app.active_viewport_idx = hit;
                ViewportInstance* vp = ensure_active_viewport(&app);
                if (!vp) continue;
                int scale_local = (int)std::lround(vp->zoom);
                if (scale_local < 1) scale_local = 1;
                float local_x = (float)mx - (app.viewport_pos.x + vp->pos.x);
                float local_y = (float)my - (app.viewport_pos.y + vp->pos.y);

                if (local_x >= 0.0f && local_y >= 0.0f &&
                    local_x < vp->size.x && local_y < vp->size.y) {
                    ImVec2 viewport_offset = compute_viewport_offset(*vp, sim, scale_local);
                    float field_x = local_x - viewport_offset.x;
                    float field_y = local_y - viewport_offset.y;
                    int ix = (int)(field_x / (float)scale_local);
                    int iy = (int)(field_y / (float)scale_local);
                    if (ix < 0 || iy < 0 || ix >= sim->nx || iy >= sim->ny) {
                        continue;
                    }
                    if (app.area_mode) {
                        app.current_area.vertices.push_back(ImVec2((float)ix, (float)iy));
                        continue;
                    }
                    if (app.placing_block) {
                        if (!app.block_first_set) {
                            app.block_first_set = true;
                            app.block_first_i = ix;
                            app.block_first_j = iy;
                        }
                        continue;
                    }
                    if (app.composer_pick_region_active) {
                        ensure_composer_initialized(&app);
                        app.composer_pick_region_viewport = app.active_viewport_idx;
                        if (!app.composer_pages.empty()) {
                            int cap = (int)app.composer_pages.size() - 1;
                            if (cap < 0) cap = 0;
                            if (app.composer_active_page < 0) app.composer_active_page = 0;
                            if (app.composer_active_page > cap) app.composer_active_page = cap;
                            app.composer_pick_region_page = app.composer_active_page;
                        } else {
                            app.composer_pick_region_page = 0;
                        }
                        app.composer_pick_region_target_item = -1;
                        app.composer_pick_region_start_norm = ImVec2((float)ix / (float)sim->nx,
                                                                     (float)iy / (float)sim->ny);
                        app.composer_pick_region_end_norm = app.composer_pick_region_start_norm;
                        app.composer_pick_region_dragging = true;
                        ui_log_add(&app, "Region tool: drag to size region (viewport %d)", app.active_viewport_idx + 1);
                        continue;
                    }
                    if (app.ruler_mode) {
                        ImVec2 grid_pt((float)ix, (float)iy);
                        if (!app.ruler_first_point_set) {
                            app.ruler_point_a = grid_pt;
                            app.ruler_first_point_set = true;
                            ui_log_add(&app,
                                       "Ruler: first point (%d, %d)",
                                       (int)grid_pt.x,
                                       (int)grid_pt.y);
                        } else {
                            app.ruler_point_b = grid_pt;
                            double dx_m = ((double)app.ruler_point_b.x - (double)app.ruler_point_a.x) *
                                          (sim->lx / (double)sim->nx);
                            double dy_m = ((double)app.ruler_point_b.y - (double)app.ruler_point_a.y) *
                                          (sim->ly / (double)sim->ny);
                            double distance_m = std::sqrt(dx_m * dx_m + dy_m * dy_m);
                            double angle_deg = std::atan2(dy_m, dx_m) * 180.0 / IM_PI;
                            ui_log_add(&app,
                                       "Ruler: %.3f m @ %.1f deg",
                                       distance_m,
                                       angle_deg);
                            if (app.show_distance_measurements) {
                                DistanceMeasurement dm;
                                dm.a = app.ruler_point_a;
                                dm.b = app.ruler_point_b;
                                dm.distance_m = distance_m;
                                dm.angle_deg = angle_deg;
                                app.measurements.distances.push_back(dm);
                            }
                            app.ruler_first_point_set = false;
                        }
                        continue;
                    }

                    // Toolbar source placement tool
                    if (app.placing_source) {
                        app.new_source_cell_i = ix;
                        app.new_source_cell_j = iy;
                        app.new_source_field = 0; // default Ez
                        app.new_source_type = (int)SRC_CW;
                        app.new_source_tab = 0;
                        // Use simulation frequency if available
                        float f_ghz = (sim->freq > 0.0) ? (float)(sim->freq * 1e-9) : 1.0f;
                        if (f_ghz <= 0.0f) f_ghz = 1.0f;
                        app.new_source_amp = 1.0f;
                        app.new_source_freq_ghz = f_ghz;
                        app.new_source_phase_deg = 0.0f;
                        app.new_source_sigma2 = 4.0f;
                        app.new_source_expr[0] = '\0'; // start empty; templates filled only in Expression tab
                        app.new_source_pause_was_paused = ui.paused;
                        ui.paused = true;
                        app.new_source_request_open = true;
                        app.new_source_modal_open = true;
                        continue;
                    }

                    // Toolbar block placement tool
                    if (app.placing_block) {
                        if (!app.block_first_set && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
                            app.block_first_set = true;
                            app.block_first_i = ix;
                            app.block_first_j = iy;
                        } else if (app.block_first_set && ImGui::IsMouseReleased(ImGuiMouseButton_Left)) {
                            int i0 = app.block_first_i;
                            int j0 = app.block_first_j;
                            int i1 = ix;
                            int j1 = iy;
                            if (i1 < i0) std::swap(i0, i1);
                            if (j1 < j0) std::swap(j0, j1);
                            double nx1 = (sim->nx > 1) ? (double)(sim->nx - 1) : 1.0;
                            double ny1 = (sim->ny > 1) ? (double)(sim->ny - 1) : 1.0;
                            app.new_block_x0 = (float)i0 / (float)nx1;
                            app.new_block_y0 = (float)j0 / (float)ny1;
                            app.new_block_x1 = (float)i1 / (float)nx1;
                            app.new_block_y1 = (float)j1 / (float)ny1;
                            app.new_block_request_open = true;
                            app.new_block_modal_open = true;
                            app.placing_block = false;
                            app.block_first_set = false;
                        }
                        continue;
                    }

                    app.last_click_i = ix;
                    app.last_click_j = iy;

                    // PRIORITY 1: Check for source drag (only if NOT in paint mode)
                    if (!ui.paint_mode) {
                        int hit_source = find_source_at_position(sim, ix, iy, 5);
                        if (hit_source >= 0) {
                            ui.dragging_source = true;
                            ui.dragged_source_idx = hit_source;
                            app.selected_source = hit_source;
                            if (hit_source < wizard.cfg.source_count) {
                                double nx1 = (sim->nx > 1) ? (double)(sim->nx - 1) : 1.0;
                                double ny1 = (sim->ny > 1) ? (double)(sim->ny - 1) : 1.0;
                                wizard.cfg.source_configs[hit_source].x =
                                    (double)sim->sources[hit_source].ix / nx1;
                                wizard.cfg.source_configs[hit_source].y =
                                    (double)sim->sources[hit_source].iy / ny1;
                            }
                            continue;  // Don't process other click actions
                        }
                    }

                    // PRIORITY 2: Paint mode (if active)
                    if (ui.paint_mode) {
                        if (ui.paint_material_id >= 0) {
                            apply_paint_with_material(sim, ix, iy, ui.paint_brush_size, ui.paint_material_id);
                        } else {
                            apply_selected_paint(sim,
                                                 ix,
                                                 iy,
                                                 ui.paint_brush_size,
                                                 ui.paint_material_type,
                                                 ui.paint_epsilon);
                        }
                    }

                    // PRIORITY 3: Other interactions (block placement, etc.)
                    else if (app.placing_block) {
                        if (!app.block_first_set) {
                            app.block_first_set = true;
                            app.block_first_i = ix;
                            app.block_first_j = iy;
                        } else {
                            int idx = app.selected_block;
                            if (idx < 0) idx = 0;
                            if (idx >= CONFIG_MAX_MATERIAL_RECTS) {
                                idx = CONFIG_MAX_MATERIAL_RECTS - 1;
                            }
                            if (wizard.cfg.material_rect_count <= idx) {
                                wizard.cfg.material_rect_count = idx + 1;
                                if (wizard.cfg.material_rect_count >
                                    CONFIG_MAX_MATERIAL_RECTS) {
                                    wizard.cfg.material_rect_count =
                                        CONFIG_MAX_MATERIAL_RECTS;
                                }
                            }
                            MaterialRectSpec& r = wizard.cfg.material_rects[idx];
                            int i0 = (app.block_first_i < ix) ? app.block_first_i : ix;
                            int i1 = (app.block_first_i > ix) ? app.block_first_i : ix;
                            int j0 = (app.block_first_j < iy) ? app.block_first_j : iy;
                            int j1 = (app.block_first_j > iy) ? app.block_first_j : iy;
                            if (i0 < 0) i0 = 0;
                            if (i1 >= sim->nx) i1 = sim->nx - 1;
                            if (j0 < 0) j0 = 0;
                            if (j1 >= sim->ny) j1 = sim->ny - 1;
                            double nx_d = (double)sim->nx;
                            double ny_d = (double)sim->ny;
                            r.x0 = (double)i0 / nx_d;
                            r.x1 = (double)(i1 + 1) / nx_d;
                            r.y0 = (double)j0 / ny_d;
                            r.y1 = (double)(j1 + 1) / ny_d;
                            app.block_first_set = false;

                            apply_wizard_materials_to_sim(wizard, &ui.bootstrap, sim);
                        }
                    }
                }
            } else if (e.type == SDL_MOUSEMOTION) {
                if (app.viewport_panning) {
                    if (!app.viewport_valid || !sim) {
                        continue;
                    }
                    ViewportInstance* vp = nullptr;
                    if (ui.panning_viewport_idx >= 0 &&
                        ui.panning_viewport_idx < 4 &&
                        app.viewports[ui.panning_viewport_idx].valid) {
                        vp = &app.viewports[ui.panning_viewport_idx];
                    } else {
                        vp = ensure_active_viewport(&app);
                    }
                    if (!vp) continue;
                    int scale_local = (int)std::lround(vp->zoom);
                    if (scale_local < 1) scale_local = 1;
                    float delta_x = (float)e.motion.x - app.pan_start_mouse.x;
                    float delta_y = (float)e.motion.y - app.pan_start_mouse.y;
                    vp->pan_x = app.pan_start_offset.x + delta_x;
                    vp->pan_y = app.pan_start_offset.y + delta_y;
                    clamp_pan_offset(vp, sim, scale_local);
                    sync_pan_from(&app, *vp);
                    show_pan_hud(&app, *vp);
                    continue;
                }
                // Handle source dragging first
                if (ui.dragging_source &&
                    ui.dragged_source_idx >= 0 &&
                    ui.dragged_source_idx < MAX_SRC) {
                    if (!app.viewport_valid) {
                        continue;
                    }

                    int mx = e.motion.x;
                    int my = e.motion.y;
                    int hit = get_viewport_at_mouse(app, mx, my);
                    if (hit >= 0) app.active_viewport_idx = hit;
                    ViewportInstance* vp = ensure_active_viewport(&app);
                    if (!vp) continue;
                    int scale_local = (int)std::lround(vp->zoom);
                    if (scale_local < 1) scale_local = 1;
                    float local_x = (float)mx - (app.viewport_pos.x + vp->pos.x);
                    float local_y = (float)my - (app.viewport_pos.y + vp->pos.y);

                    if (local_x < 0.0f || local_y < 0.0f ||
                        local_x >= vp->size.x || local_y >= vp->size.y) {
                        continue;
                    }

                    ImVec2 viewport_offset = compute_viewport_offset(*vp, sim, scale_local);
                    float field_x = local_x - viewport_offset.x;
                    float field_y = local_y - viewport_offset.y;
                    int ix = (int)(field_x / (float)scale_local);
                    int iy = (int)(field_y / (float)scale_local);

                    // Clamp to valid grid range (1 cell margin)
                    if (ix < 1) ix = 1;
                    if (ix >= sim->nx - 1) ix = sim->nx - 2;
                    if (iy < 1) iy = 1;
                    if (iy >= sim->ny - 1) iy = sim->ny - 2;

                    sim->sources[ui.dragged_source_idx].ix = ix;
                    sim->sources[ui.dragged_source_idx].iy = iy;

                    if (ui.dragged_source_idx < wizard.cfg.source_count) {
                        double nx1 = (sim->nx > 1) ? (double)(sim->nx - 1) : 1.0;
                        double ny1 = (sim->ny > 1) ? (double)(sim->ny - 1) : 1.0;
                        wizard.cfg.source_configs[ui.dragged_source_idx].x =
                            (double)ix / nx1;
                        wizard.cfg.source_configs[ui.dragged_source_idx].y =
                            (double)iy / ny1;
                    }
                }
                // Then handle paint drag
                else if (ui.paint_mode &&
                         (e.motion.state & SDL_BUTTON_LMASK)) {
                    if (!app.viewport_valid) {
                        continue;
                    }
                    int mx = e.motion.x;
                    int my = e.motion.y;
                    int hit = get_viewport_at_mouse(app, mx, my);
                    if (hit >= 0) app.active_viewport_idx = hit;
                    ViewportInstance* vp = ensure_active_viewport(&app);
                    if (!vp) continue;
                    int scale_local = (int)std::lround(vp->zoom);
                    if (scale_local < 1) scale_local = 1;
                    float local_x = (float)mx - (app.viewport_pos.x + vp->pos.x);
                    float local_y = (float)my - (app.viewport_pos.y + vp->pos.y);
                    if (local_x < 0.0f || local_y < 0.0f) {
                        continue;
                    }
                    if (local_x >= vp->size.x || local_y >= vp->size.y) {
                        continue;
                    }
                    ImVec2 viewport_offset = compute_viewport_offset(*vp, sim, scale_local);
                    float field_x = local_x - viewport_offset.x;
                    float field_y = local_y - viewport_offset.y;
                    int ix = (int)(field_x / (float)scale_local);
                    int iy = (int)(field_y / (float)scale_local);
                    if (ix < 0 || iy < 0 || ix >= sim->nx || iy >= sim->ny) {
                        continue;
                    }
                    if (ui.paint_material_id >= 0) {
                        apply_paint_with_material(sim, ix, iy, ui.paint_brush_size, ui.paint_material_id);
                    } else {
                        apply_selected_paint(sim,
                                             ix,
                                             iy,
                                             ui.paint_brush_size,
                                             ui.paint_material_type,
                                             ui.paint_epsilon);
                    }
                }
            } else if (e.type == SDL_MOUSEBUTTONUP && e.button.button == SDL_BUTTON_MIDDLE) {
                if (app.viewport_panning) {
                    app.viewport_panning = false;
                    ui.shift_right_panning = false;
                    ui.panning_viewport_idx = -1;
                }
            } else if (e.type == SDL_MOUSEBUTTONUP && e.button.button == SDL_BUTTON_RIGHT) {
                if (ui.shift_right_panning || app.viewport_panning) {
                    app.viewport_panning = false;
                    ui.shift_right_panning = false;
                    ui.panning_viewport_idx = -1;
                }
            } else if (e.type == SDL_MOUSEBUTTONUP && e.button.button == SDL_BUTTON_LEFT) {
                if (app.viewport_panning) {
                    app.viewport_panning = false;
                    ui.shift_right_panning = false;
                    ui.panning_viewport_idx = -1;
                }

                if (ui.dragging_source) {
                    if (ui.dragged_source_idx >= 0 && ui.dragged_source_idx < MAX_SRC) {
                        ui_log_add(&app,
                                   "Source %d moved to (%d, %d)",
                                   ui.dragged_source_idx,
                                   sim->sources[ui.dragged_source_idx].ix,
                                   sim->sources[ui.dragged_source_idx].iy);
                    }
                    ui.dragging_source = false;
                    ui.dragged_source_idx = -1;
                }

                // Finalize block placement on mouse up if we have a start cell
                if (app.placing_block && app.block_first_set && app.viewport_valid) {
                    int mx = e.button.x;
                    int my = e.button.y;
                    int hit = get_viewport_at_mouse(app, mx, my);
                    if (hit >= 0) app.active_viewport_idx = hit;
                    ViewportInstance* vp = ensure_active_viewport(&app);
                    if (vp) {
                        int scale_local = (int)std::lround(vp->zoom);
                        if (scale_local < 1) scale_local = 1;
                        float local_x = (float)mx - (app.viewport_pos.x + vp->pos.x);
                        float local_y = (float)my - (app.viewport_pos.y + vp->pos.y);
                        if (local_x >= 0.0f && local_y >= 0.0f &&
                            local_x < vp->size.x && local_y < vp->size.y) {
                            ImVec2 viewport_offset = compute_viewport_offset(*vp, sim, scale_local);
                            float field_x = local_x - viewport_offset.x;
                            float field_y = local_y - viewport_offset.y;
                            int ix = (int)(field_x / (float)scale_local);
                            int iy = (int)(field_y / (float)scale_local);
                            if (ix >= 0 && iy >= 0 && ix < sim->nx && iy < sim->ny) {
                                int i0 = app.block_first_i;
                                int j0 = app.block_first_j;
                                int i1 = ix;
                                int j1 = iy;
                                if (i1 < i0) std::swap(i0, i1);
                                if (j1 < j0) std::swap(j0, j1);
                                double nx1 = (sim->nx > 1) ? (double)(sim->nx - 1) : 1.0;
                                double ny1 = (sim->ny > 1) ? (double)(sim->ny - 1) : 1.0;
                                app.new_block_x0 = (float)i0 / (float)nx1;
                                app.new_block_y0 = (float)j0 / (float)ny1;
                                app.new_block_x1 = (float)(i1 + 1) / (float)nx1;
                                app.new_block_y1 = (float)(j1 + 1) / (float)ny1;
                                app.new_block_request_open = true;
                                app.new_block_modal_open = true;
                            }
                        }
                    }
                    app.block_first_set = false;
                    app.placing_block = false;
                }
            }
        }


        wizard.advanced = !app.basic_mode;
        ImGui_ImplSDL2_NewFrame();
        ImGui_ImplSDLRenderer2_NewFrame();
        ImGui::NewFrame();
        ImGuiViewport* main_viewport = ImGui::GetMainViewport();
        const float status_bar_h = 26.0f;
        ImVec2 host_pos = main_viewport->Pos;
        ImVec2 host_size = ImVec2(main_viewport->Size.x, main_viewport->Size.y - status_bar_h);
        if (host_size.y < 0.0f) host_size.y = 0.0f;

        // (New Source modal moved to end of frame to avoid input blocking)

        ImGui::SetNextWindowPos(host_pos);
        ImGui::SetNextWindowSize(host_size);
        ImGui::SetNextWindowViewport(main_viewport->ID);
        ImGuiWindowFlags host_flags = ImGuiWindowFlags_NoDocking |
                                      ImGuiWindowFlags_NoTitleBar |
                                      ImGuiWindowFlags_NoCollapse |
                                      ImGuiWindowFlags_NoResize |
                                      ImGuiWindowFlags_NoMove |
                                      ImGuiWindowFlags_NoBringToFrontOnFocus |
                                      ImGuiWindowFlags_NoNavFocus |
                                      ImGuiWindowFlags_NoBackground |
                                      ImGuiWindowFlags_MenuBar;
        ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 0.0f);
        ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 0.0f);
        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0.0f, 0.0f));
        ImGui::Begin("DockSpaceHost", nullptr, host_flags);
        ImGui::PopStyleVar(3);

        ImGuiID dockspace_id = ImGui::GetID("MainDockSpace");


        if (!ui.layout_initialized && !ui.has_saved_layout) {
            ui.layout_dirty = true;
        }
        if (ui.layout_dirty) {
            apply_layout_preset(dockspace_id, ui.current_layout);
            ui.layout_dirty = false;
            ui.layout_initialized = true;
        }

        ImGui::DockSpace(dockspace_id, ImVec2(0.0f, 0.0f), ImGuiDockNodeFlags_None);

        if (ImGui::BeginMenuBar()) {
            if (ImGui::BeginMenu("File")) {
                if (ImGui::MenuItem("Save Configuration...", "Ctrl+S")) {
                    sync_sim_to_wizard_config(sim, &wizard);
                    const char* save_path = "configs/saved_config.json";
                    if (save_config_json(save_path, &wizard.cfg)) {
                        ui_log_add(&app, "Configuration saved: %s", save_path);
                    } else {
                        ui_log_add(&app, "Failed to save configuration");
                    }
                }

                ImGui::Separator();

                if (ImGui::MenuItem("Load Waveguide Preset", "F5")) {
                    SimulationConfig cfg = SIM_CONFIG_DEFAULTS;
                    char errbuf[256];
                    if (config_loader_parse_file("configs/waveguide.json", &cfg, errbuf,
                                                 sizeof(errbuf))) {
                        if (rebootstrap_simulation(&cfg, &ui.bootstrap, &sim, &ui.scope, ui.scale)) {
                            wizard_init_from_config(wizard, &cfg);
                            for (int i = 0; i < 4; ++i) {
                                int tmp_scale = (int)std::lround(kDefaultViewportZoom);
                                if (tmp_scale < 1) tmp_scale = 1;
                                reset_view_transform(&app.viewports[i],
                                                     render,
                                                     sim,
                                                     &tmp_scale,
                                                     kDefaultViewportZoom);
                            }
                            ui.scale = (int)std::lround(kDefaultViewportZoom);
                            if (ui.scale < 1) ui.scale = 1;

                            ui.width = sim->nx * ui.scale;
                            ui.height = sim->ny * ui.scale;
                            if (ui.width < kMinWindowWidth) ui.width = kMinWindowWidth;
                            if (ui.height < kMinWindowHeight) ui.height = kMinWindowHeight;
                            SDL_SetWindowSize(render->window, ui.width, ui.height);
                            app.window_width = ui.width;
                            app.window_height = ui.height;

                            ui.vmax_smooth = sim->step_Ez_absmax;
                            if (ui.vmax_smooth <= 0.0) ui.vmax_smooth = 1.0;
                            ui.scope_vmax = 1.0;
                            ui.auto_rescale = true;
                            ui.hold_color = false;
                            ui.hold_scope = false;

                            ui_log_add(&app, "Loaded: waveguide.json");
                        } else {
                            ui_log_add(&app, "Failed to load: waveguide.json");
                        }
                    } else {
                        ui_log_add(&app, "Failed to parse: waveguide.json");
                    }
                }

                if (ImGui::MenuItem("Load CPW Filter Preset", "F6")) {
                    SimulationConfig cfg = SIM_CONFIG_DEFAULTS;
                    char errbuf[256];
                    if (config_loader_parse_file("configs/cpw_filter.json", &cfg, errbuf,
                                                 sizeof(errbuf))) {
                        if (rebootstrap_simulation(&cfg, &ui.bootstrap, &sim, &ui.scope, ui.scale)) {
                            wizard_init_from_config(wizard, &cfg);
                            for (int i = 0; i < 4; ++i) {
                                int tmp_scale = (int)std::lround(kDefaultViewportZoom);
                                if (tmp_scale < 1) tmp_scale = 1;
                                reset_view_transform(&app.viewports[i],
                                                     render,
                                                     sim,
                                                     &tmp_scale,
                                                     kDefaultViewportZoom);
                            }
                            ui.scale = (int)std::lround(kDefaultViewportZoom);
                            if (ui.scale < 1) ui.scale = 1;

                            ui.width = sim->nx * ui.scale;
                            ui.height = sim->ny * ui.scale;
                            if (ui.width < kMinWindowWidth) ui.width = kMinWindowWidth;
                            if (ui.height < kMinWindowHeight) ui.height = kMinWindowHeight;
                            SDL_SetWindowSize(render->window, ui.width, ui.height);
                            app.window_width = ui.width;
                            app.window_height = ui.height;

                            ui.vmax_smooth = sim->step_Ez_absmax;
                            if (ui.vmax_smooth <= 0.0) ui.vmax_smooth = 1.0;
                            ui.scope_vmax = 1.0;
                            ui.auto_rescale = true;
                            ui.hold_color = false;
                            ui.hold_scope = false;

                            ui_log_add(&app, "Loaded: cpw_filter.json");
                        } else {
                            ui_log_add(&app, "Failed to load: cpw_filter.json");
                        }
                    } else {
                        ui_log_add(&app, "Failed to parse: cpw_filter.json");
                    }
                }

                ImGui::Separator();

                if (ImGui::MenuItem("Quit", "ESC")) {
                    ui.running = false;
                }

                ImGui::EndMenu();
            }

            if (ImGui::BeginMenu("View")) {
                ImGui::MenuItem("Grid & Domain", nullptr, &app.show_grid_panel);
                ImGui::MenuItem("Scenes", nullptr, &app.show_scene_panel);
                ImGui::MenuItem("Sources", nullptr, &app.show_sources_panel);
                ImGui::MenuItem("Blocks", nullptr, &app.show_blocks_panel);
                ImGui::MenuItem("Material Legend", nullptr, &app.show_material_legend);
                ImGui::MenuItem("Run Controls", nullptr, &app.show_run_panel);
                ImGui::MenuItem("Run Settings", nullptr, &app.show_run_settings_panel);
                ImGui::MenuItem("Probes", nullptr, &app.show_probes_panel);
                ImGui::MenuItem("Scope / FFT", nullptr, &app.show_scope_window);
                ImGui::MenuItem("Log", nullptr, &app.show_log_panel);
                ImGui::Separator();
                ImGui::MenuItem("Grid Overlay", nullptr, &app.show_grid_overlay);
                ImGui::MenuItem("Axis Overlay", nullptr, &app.show_axis_overlay);
                if (ImGui::BeginMenu("Theme")) {
                    auto set_theme = [&](ThemePreset preset) {
                        ui.current_theme = preset;
                        app.theme_preset = (int)preset;
                        refresh_theme(ui);
                    };
                    if (ImGui::MenuItem("Dark Professional", nullptr, ui.current_theme == THEME_PRESET_DARK_PRO)) {
                        set_theme(THEME_PRESET_DARK_PRO);
                    }
                    if (ImGui::MenuItem("Blender Inspired", nullptr, ui.current_theme == THEME_PRESET_BLENDER)) {
                        set_theme(THEME_PRESET_BLENDER);
                    }
                    if (ImGui::MenuItem("Light Mode", nullptr, ui.current_theme == THEME_PRESET_LIGHT)) {
                        set_theme(THEME_PRESET_LIGHT);
                    }
                    if (ImGui::MenuItem("High Contrast", nullptr, ui.current_theme == THEME_PRESET_HIGH_CONTRAST)) {
                        set_theme(THEME_PRESET_HIGH_CONTRAST);
                    }
                    ImGui::Separator();
                    if (ImGui::BeginMenu("Accent Palette")) {
                        for (int i = 0; i < 6; ++i) {
                            if (ImGui::MenuItem(ACCENT_NAMES[i], nullptr, ui.current_accent == i)) {
                                ui.current_accent = i;
                                app.accent_color = accent_from_palette(ui.current_accent);
                                refresh_theme(ui);
                            }
                        }
                        ImGui::EndMenu();
                    }
                    if (ImGui::ColorEdit3("Accent Color",
                                          (float*)&app.accent_color,
                                          ImGuiColorEditFlags_NoInputs | ImGuiColorEditFlags_DisplayRGB)) {
                        refresh_theme(ui);
                    }
                    ImGui::EndMenu();
                }
                ImGui::EndMenu();
            }

            if (ImGui::BeginMenu("Layout")) {
                if (ImGui::MenuItem("Beginner", "F2")) {
                    ui.current_layout = LAYOUT_BEGINNER;
                    ui.layout_dirty = true;
                }
                if (ImGui::MenuItem("Power User", "F3")) {
                    ui.current_layout = LAYOUT_POWER_USER;
                    ui.layout_dirty = true;
                }
                if (ImGui::MenuItem("Analysis", "F4")) {
                    ui.current_layout = LAYOUT_ANALYSIS;
                    ui.layout_dirty = true;
                }
                if (ImGui::MenuItem("Canvas First", "F7")) {
                    ui.current_layout = LAYOUT_CANVAS_FIRST;
                    ui.layout_dirty = true;
                }
                ImGui::Separator();
                if (ImGui::MenuItem("Reset Layout")) {
                    ui.layout_dirty = true;
                }
                if (ImGui::MenuItem("Save Layout...")) {
                    ImGui::SaveIniSettingsToDisk("custom_layout.ini");
                    ui_log_add(&app, "Layout saved: custom_layout.ini");
                }
                if (ImGui::MenuItem("Load Layout...")) {
                    ImGui::LoadIniSettingsFromDisk("custom_layout.ini");
                    ui_log_add(&app, "Layout loaded: custom_layout.ini");
                    ui.layout_dirty = true;
                }
                ImGui::EndMenu();
            }

            if (ImGui::BeginMenu("Materials")) {
                if (ImGui::MenuItem("Material Browser...", "M")) {
                    app.material_browser_open = true;
                }
                ImGui::EndMenu();
            }

            if (ImGui::BeginMenu("Analysis")) {
                if (ImGui::MenuItem("S-Parameters...")) {
                    app.sparam_window_open = true;
                }
                if (ImGui::MenuItem("Smith Chart...")) {
                    app.smith_chart_open = true;
                }
                if (ImGui::MenuItem("Measurement History...", nullptr, &app.show_measurement_history)) {
                }
                if (ui.paused) {
                    ImGui::Separator();
                    if (ImGui::MenuItem("Save Scope Snapshot (PNG)")) {
                        std::filesystem::create_directories("recordings");
                        SDL_Surface* surf = composer_render_scope_surface(&app, render, &ui.scope, 800, 480);
                        if (surf) {
                            time_t now = time(nullptr);
                            struct tm* tm_info = localtime(&now);
                            char fname[128];
                            std::snprintf(fname,
                                          sizeof(fname),
                                          "scope_%04d%02d%02d_%02d%02d%02d.png",
                                          tm_info->tm_year + 1900,
                                          tm_info->tm_mon + 1,
                                          tm_info->tm_mday,
                                          tm_info->tm_hour,
                                          tm_info->tm_min,
                                          tm_info->tm_sec);
                            std::filesystem::path outp = std::filesystem::path("recordings") / fname;
                            if (save_surface_png(outp, surf)) {
                                std::snprintf(app.composer_status, sizeof(app.composer_status), "Saved scope: %s", outp.string().c_str());
                                std::snprintf(app.composer_last_export_path, sizeof(app.composer_last_export_path), "%s", outp.parent_path().string().c_str());
                                ui_log_add(&app, "Saved scope snapshot: %s", outp.string().c_str());
                            }
                            SDL_FreeSurface(surf);
                        }
                    }
                    if (ImGui::MenuItem("Save FFT Snapshot (PNG)")) {
                        std::filesystem::create_directories("recordings");
                        SDL_Surface* surf = composer_render_fft_surface(&app, render, sim, &ui.scope, 800, 480);
                        if (surf) {
                            time_t now = time(nullptr);
                            struct tm* tm_info = localtime(&now);
                            char fname[128];
                            std::snprintf(fname,
                                          sizeof(fname),
                                          "fft_%04d%02d%02d_%02d%02d%02d.png",
                                          tm_info->tm_year + 1900,
                                          tm_info->tm_mon + 1,
                                          tm_info->tm_mday,
                                          tm_info->tm_hour,
                                          tm_info->tm_min,
                                          tm_info->tm_sec);
                            std::filesystem::path outp = std::filesystem::path("recordings") / fname;
                            if (save_surface_png(outp, surf)) {
                                std::snprintf(app.composer_status, sizeof(app.composer_status), "Saved FFT: %s", outp.string().c_str());
                                std::snprintf(app.composer_last_export_path, sizeof(app.composer_last_export_path), "%s", outp.parent_path().string().c_str());
                                ui_log_add(&app, "Saved FFT snapshot: %s", outp.string().c_str());
                            }
                            SDL_FreeSurface(surf);
                        }
                    }
                    if (ImGui::MenuItem("Save Legend Snapshot (PNG)")) {
                        std::filesystem::create_directories("recordings");
                        SDL_Surface* surf = composer_render_legend_surface(render, 400, 300);
                        if (surf) {
                            time_t now = time(nullptr);
                            struct tm* tm_info = localtime(&now);
                            char fname[128];
                            std::snprintf(fname,
                                          sizeof(fname),
                                          "legend_%04d%02d%02d_%02d%02d%02d.png",
                                          tm_info->tm_year + 1900,
                                          tm_info->tm_mon + 1,
                                          tm_info->tm_mday,
                                          tm_info->tm_hour,
                                          tm_info->tm_min,
                                          tm_info->tm_sec);
                            std::filesystem::path outp = std::filesystem::path("recordings") / fname;
                            if (save_surface_png(outp, surf)) {
                                std::snprintf(app.composer_status, sizeof(app.composer_status), "Saved legend: %s", outp.string().c_str());
                                std::snprintf(app.composer_last_export_path, sizeof(app.composer_last_export_path), "%s", outp.parent_path().string().c_str());
                                ui_log_add(&app, "Saved legend snapshot: %s", outp.string().c_str());
                            }
                            SDL_FreeSurface(surf);
                        }
                    }
                }
                ImGui::EndMenu();
            }

            if (ImGui::BeginMenu("Tools")) {
                ImGui::MenuItem("Print Composer...", nullptr, &app.show_print_composer);
                ImGui::EndMenu();
            }

            ImGui::EndMenuBar();
        }

        ImGui::End();

        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0.0f, 0.0f));
        ImGuiWindowFlags viewport_flags = ImGuiWindowFlags_NoScrollbar |
                                              ImGuiWindowFlags_NoScrollWithMouse |
                                              ImGuiWindowFlags_NoCollapse |
                                              ImGuiWindowFlags_NoSavedSettings |
                                              ImGuiWindowFlags_NoBackground;
        ImGui::SetNextWindowDockID(dockspace_id, ImGuiCond_FirstUseEver);
        if (ImGui::Begin("Viewport", nullptr, viewport_flags)) {
            ImVec2 win_pos = ImGui::GetWindowPos();
            ImVec2 content_min = ImGui::GetWindowContentRegionMin();
            ImVec2 content_max = ImGui::GetWindowContentRegionMax();
            ImVec2 content_pos = ImVec2(win_pos.x + content_min.x, win_pos.y + content_min.y);
            ImVec2 avail = ImVec2(content_max.x - content_min.x, content_max.y - content_min.y);
            app.viewport_pos = content_pos;
            app.viewport_size = avail;
            app.viewport_valid = (avail.x > 4.0f && avail.y > 4.0f);
        } else {
            app.viewport_valid = false;
        }
        ImGui::End();
        ImGui::PopStyleVar();

        // Left toolbar (docked by default)
        if (app.show_toolbar_panel) {
            ImGuiWindowFlags tb_flags = ImGuiWindowFlags_NoTitleBar |
                                        ImGuiWindowFlags_NoScrollbar |
                                        ImGuiWindowFlags_NoCollapse |
                                        ImGuiWindowFlags_NoResize;
            ImGui::SetNextWindowDockID(dockspace_id, ImGuiCond_FirstUseEver);
            ImGui::SetNextWindowSizeConstraints(ImVec2(56.0f, 200.0f), ImVec2(56.0f, FLT_MAX));
            if (ImGui::Begin(kToolbarWindowName, &app.show_toolbar_panel, tb_flags)) {
                ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(4, 6));
                ImGui::PushStyleVar(ImGuiStyleVar_FrameRounding, 4.0f);
                ImVec2 btn = ImVec2(36, 32);
                ImDrawList* dl = ImGui::GetWindowDrawList();
                auto IconButton = [&](ToolbarIcon icon, const char* tooltip, bool active = false) {
                    ImVec2 p = ImGui::GetCursorScreenPos();
                    bool pressed = ImGui::InvisibleButton(tooltip, btn);
                    bool hovered = ImGui::IsItemHovered();
                    ImU32 col = ImGui::GetColorU32((active || hovered) ? ImGuiCol_Text : ImGuiCol_TextDisabled);
                    draw_toolbar_icon(dl, p, btn, icon, col);
                    if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayNone) && tooltip) {
                        ImGui::SetTooltip("%s", tooltip);
                    }
                    return pressed;
                };
                if (IconButton(ICON_SRC_ADD, "Add Source", app.placing_source)) {
                    app.placing_source = !app.placing_source;
                    if (app.placing_source) {
                        ui.paint_mode = false;
                        app.placing_block = false;
                        app.area_mode = false;
                        app.ruler_mode = false;
                        ui_log_add(&app,
                                   "Source tool: click in viewport to place a source (Esc to cancel).");
                    } else {
                        ui_log_add(&app, "Source tool: cancelled.");
                    }
                }
                if (IconButton(ICON_BLOCK_ADD, "Add Block", app.placing_block)) {
                    app.placing_block = !app.placing_block;
                    if (app.placing_block) {
                        app.placing_source = false;
                        ui.paint_mode = false;
                        app.block_first_set = false;
                        app.block_first_i = app.block_first_j = -1;
                        ui_log_add(&app, "Block tool: click in viewport to place a 1-cell block (Esc to cancel).");
                        app.show_blocks_panel = true;
                    } else {
                        ui_log_add(&app, "Block tool: cancelled.");
                    }
                }
                if (IconButton(ICON_REGION, "Pick Region (Composer)", app.composer_pick_region_active)) {
                    ensure_composer_initialized(&app);
                    app.composer_pick_region_active = !app.composer_pick_region_active;
                    app.composer_pick_region_dragging = false;
                    app.composer_pick_region_viewport = std::clamp(app.active_viewport_idx, 0, 3);
                    if (!app.composer_pages.empty()) {
                        int cap = (int)app.composer_pages.size() - 1;
                        if (cap < 0) cap = 0;
                        if (app.composer_active_page < 0) app.composer_active_page = 0;
                        if (app.composer_active_page > cap) app.composer_active_page = cap;
                        app.composer_pick_region_page = app.composer_active_page;
                    } else {
                        app.composer_pick_region_page = 0;
                    }
                    app.composer_pick_region_target_item = -1;
                    app.pick_region_active = app.composer_pick_region_active;
                    if (app.composer_pick_region_active) {
                        ui_log_add(&app, "Region tool: drag in a viewport to capture region (Esc to cancel).");
                    } else {
                        ui_log_add(&app, "Region tool: cancelled.");
                    }
                }
                if (IconButton(ICON_SNAP, "Snap / Probes")) {
                    app.show_probes_panel = true;
                }
                if (IconButton(ICON_PAINT, "Paint mode / Materials", ui.paint_mode)) app.show_blocks_panel = true;
                if (IconButton(ICON_RESET_VIEW, "Reset View")) {
                    app.viewport_pan_x = app.viewport_pan_y = 0.0f;
                    app.viewport_zoom = kDefaultViewportZoom;
                }
                if (IconButton(ICON_LAYOUT, "Layout presets")) {
                    // trigger reset layout
                    ImGuiContext& g = *ImGui::GetCurrentContext();
                    g.IO.ConfigDockingAlwaysTabBar = g.IO.ConfigDockingAlwaysTabBar; // no-op to avoid unused
                    // handled via menu; here just log
                    ui_log_add(&app, "Tip: use Layout menu to switch presets");
                }
                if (IconButton(ICON_COMPOSER, "Print Composer")) app.show_print_composer = true;
                if (IconButton(ICON_HELP, "Help / Log")) app.show_log_panel = true;
                ImGui::PopStyleVar(2);
            }
            ImGui::End();
        }

        // If docking collapses the viewport window to nearly zero, fall back to host area
        if (!app.viewport_valid) {
            float menu_h = ImGui::GetFrameHeight();
            app.viewport_pos = ImVec2(host_pos.x, host_pos.y + menu_h);
            app.viewport_size = ImVec2(host_size.x, host_size.y - menu_h);
            app.viewport_valid = (app.viewport_size.x > 4.0f && app.viewport_size.y > 4.0f);
        }
        compute_viewport_layout(&app, app.viewport_size);

        if (app.show_grid_panel) {
            if (ImGui::Begin("Grid & Domain", &app.show_grid_panel)) {
                draw_grid_panel(&wizard, &app);
            }
            ImGui::End();
        }
        if (app.show_scene_panel) {
            if (ImGui::Begin("Scenes", &app.show_scene_panel)) {
                draw_scene_panel(sim, wizard);
            }
            ImGui::End();
        }
        if (app.show_sources_panel) {
            if (ImGui::Begin("Sources", &app.show_sources_panel)) {
                draw_sources_panel(sim, wizard, &app);
            }
            ImGui::End();
        }
        if (app.show_blocks_panel) {
            if (ImGui::Begin("Materials / Blocks", &app.show_blocks_panel)) {
                draw_blocks_panel(wizard, &ui.bootstrap, sim, &app);
            }
            ImGui::End();
        }
        if (app.show_material_legend) {
            if (ImGui::Begin("Material Legend", &app.show_material_legend)) {
                draw_material_legend(&app, sim, &wizard, &ui.bootstrap);
            }
            ImGui::End();
        }
        if (app.show_probes_panel) {
            if (ImGui::Begin("Probes", &app.show_probes_panel)) {
                draw_probes_panel(sim);
            }
            ImGui::End();
        }
        if (app.show_run_panel) {
            if (ImGui::Begin("Run Controls", &app.show_run_panel)) {
                ImGui::SetNextItemOpen(false, ImGuiCond_Once);
                if (ImGui::CollapsingHeader("Simulation Controls")) {
                    float right_w = ImGui::GetContentRegionAvail().x;
                    ImVec2 button_size(ImMax(0.0f, right_w * 0.45f), 0.0f);
                    if (ImGui::Button(ui.paused ? "Resume" : "Pause", button_size)) {
                        ui.paused = !ui.paused;
                    }
                    ImGui::SameLine();
                    ImGui::Text("Space");

                    ImGui::Separator();

                    ImGui::TextUnformatted("Frequency");
                    ImGui::Indent();
                    float freq_ghz = (float)(sim->freq * 1e-9);
                    if (ImGui::SliderFloat("GHz", &freq_ghz, 0.001f, 5.0f, "%.3f", ImGuiSliderFlags_Logarithmic)) {
                        double new_freq = (double)freq_ghz * 1e9;
                        if (new_freq > 0.0) {
                            fdtd_update_grid_for_freq(sim, new_freq);
                            double current_time = (double)sim->timestep * sim->dt;
                            sources_set_freq(sim->sources, new_freq, current_time);
                        }
                    }
                    if (ImGui::IsItemHovered()) {
                        ImGui::SetTooltip("Adjust simulation frequency (1 MHz - 5 GHz)");
                    }
                    ImGui::Unindent();

                    ImGui::Separator();

                    ImGui::TextUnformatted("Speed");
                    ImGui::Indent();
                    if (ImGui::SliderInt("steps/frame", &ui.steps_per_frame, 1, 50)) {
                    }
                    if (ImGui::IsItemHovered()) {
                        ImGui::SetTooltip("Number of simulation steps per rendered frame");
                    }
                    ImGui::Unindent();

                    ImGui::Separator();
                    ImGui::TextUnformatted("Paint Mode");
                    ImGui::Indent();
                    ImGui::Text("Active: %s (M/U)", ui.paint_mode ? "YES" : "NO");
                    if (ui.paint_mode) {
                        if (ui.paint_material_id >= 0) {
                            const Material* mat = material_library_get_by_id(ui.paint_material_id);
                            if (mat) {
                                ImVec4 color = ImVec4(mat->color_r / 255.0f,
                                                      mat->color_g / 255.0f,
                                                      mat->color_b / 255.0f,
                                                      1.0f);
                                ImGui::PushStyleColor(ImGuiCol_Text, color);
                                ImGui::Text("Material: %s", mat->name);
                                ImGui::PopStyleColor();
                                if (mat->type == MAT_TYPE_PEC) {
                                    ImGui::TextDisabled("(Perfect conductor)");
                                } else if (mat->type == MAT_TYPE_PMC) {
                                    ImGui::TextDisabled("(Magnetic conductor)");
                                } else {
                                    ImGui::Text("eps_r = %.2f", mat->epsilon_r);
                                    if (mat->tan_delta > 0.0) {
                                        ImGui::Text("tan(delta) = %.4f", mat->tan_delta);
                                    }
                                }
                            }
                        } else {
                            const char* type_label = (ui.paint_material_type == 0)
                                                         ? "PEC"
                                                         : (ui.paint_material_type == 1) ? "PMC"
                                                                                       : "Dielectric";
                            ImGui::Text("Type: %s", type_label);
                            if (ui.paint_material_type == 2) {
                                ImGui::Text("eps_r = %.2f", ui.paint_epsilon);
                            }
                        }
                        ImGui::Text("Brush radius: %d", ui.paint_brush_size);
                    }
                    ImGui::Unindent();

                    ImGui::Separator();

                    ImGui::TextUnformatted("Status");
                    ImGui::Indent();
                    ImGui::Text("Step: %d", sim->timestep);
                    ImGui::Text("FPS: %.1f", ui.fps_avg);
                    ImGui::Unindent();

                    if (ImGui::TreeNode("Grid Info")) {
                        ImGui::Text("Size: %d x %d", sim->nx, sim->ny);
                        ImGui::Text("Domain: %.3f x %.3f m", sim->lx, sim->ly);
                        ImGui::Text("dt: %.3e s", sim->dt);
                        ImGui::Text("freq: %.3f GHz", sim->freq * 1e-9);
                        ImGui::TreePop();
                    }

                    ImGui::Separator();
                    ImGui::TextUnformatted("Visualization Scale");
                    ImGui::Indent();
                    const char* mode_str = "Manual (L)";
                    if (ui.auto_rescale && !ui.hold_color && !ui.hold_scope) {
                        mode_str = "Auto (A)";
                    } else if (ui.hold_color) {
                        mode_str = "Hold Color (H)";
                    } else if (ui.hold_scope) {
                        mode_str = "Hold Scope (J)";
                    }
                    ImGui::Text("Mode: %s", mode_str);
                    ImGui::Text("Field vmax: %.3e", ui.vmax_smooth);
                    ImGui::Text("Scope vmax: %.3e", ui.scope_vmax);
                    ImGui::Unindent();

                    ImGui::Separator();
                    ImGui::Checkbox("Basic mode", &app.basic_mode);

                    ImGui::Separator();
                    if (ImGui::Button(app.show_grid_overlay ? "Hide grid" : "Show grid")) {
                        app.show_grid_overlay = !app.show_grid_overlay;
                    }
                }
            }
            ImGui::End();
        }
        if (app.show_run_settings_panel) {
            if (ImGui::Begin("Run Settings", &app.show_run_settings_panel)) {
                draw_run_settings_panel(&wizard, &app);
            }
            ImGui::End();
        }

        if (app.show_scope_window) {
            if (ImGui::Begin("Scope", &app.show_scope_window)) {
                if (ImGui::BeginTabBar("ScopeTabs", ImGuiTabBarFlags_None)) {
                    if (ImGui::BeginTabItem("Scope")) {
                        if (ui.scope.y && ui.scope.n > 0) {
                            const int N = ui.scope.n;
                            static float values[1024];
                            int max_samples = (N <= (int)(sizeof(values) / sizeof(values[0]))) ? N : (int)(sizeof(values) / sizeof(values[0]));
                            double vmin = 0.0, vmax_scope = 0.0;
                            bool first = true;
                            for (int i = 0; i < max_samples; ++i) {
                                int idx = (ui.scope.head + i) % N;
                                double v = ui.scope.y[idx];
                                values[i] = (float)v;
                                if (first) {
                                    vmin = vmax_scope = v;
                                    first = false;
                                } else {
                                    if (v < vmin) vmin = v;
                                    if (v > vmax_scope) vmax_scope = v;
                                }
                            }

                            float ymin = 0.0f;
                            float ymax = 0.0f;
                            if (ui.scope_vmax > 0.0) {
                                ymax = (float)ui.scope_vmax;
                                ymin = -ymax;
                            } else {
                                ymin = (float)vmin;
                                ymax = (float)vmax_scope;
                                if (ymin == ymax) {
                                    ymin -= 1.0f;
                                    ymax += 1.0f;
                                }
                            }

                            ImVec2 plot_size = ImGui::GetContentRegionAvail();
                            if (plot_size.y < 120.0f) plot_size.y = 120.0f;
                            ImGui::PlotLines("Probe Ez(center)", values, max_samples, 0, nullptr, ymin, ymax, plot_size);
                        } else {
                            ImGui::TextUnformatted("Scope: no data available");
                        }
                        ImGui::EndTabItem();
                    }
                    if (ImGui::BeginTabItem("FFT")) {
                        if (ui.scope.n > 0 && sim) {
                            static bool use_db_scale = true;
                            ImGui::Checkbox("dB Scale", &use_db_scale);
                            static double fft_freq[1024];
                            static double fft_mag[1024];
                            static double fft_mag_db[1024];
                            static double fft_phase[1024];
                            int fft_points =
                                compute_scope_fft(&ui.scope, sim->dt, fft_freq, fft_mag, fft_phase,
                                                  IM_ARRAYSIZE(fft_freq));
                            if (fft_points > 1) {
                                int plot_count = fft_points - 1;
                                const double eps = 1e-12;
                                if (use_db_scale) {
                                    for (int i = 0; i < fft_points; ++i) {
                                        fft_mag_db[i] = 20.0 * std::log10(fft_mag[i] + eps);
                                    }
                                }
                                const double* mag_view = use_db_scale ? fft_mag_db : fft_mag;
                                const char* mag_label = use_db_scale ? "FFT (dB)" : "FFT";
                                const double* freq_view = fft_freq + 1;
                                const double* mag_plot = mag_view + 1;
                                const double* phase_plot = fft_phase + 1;
                                if (plot_count > 0 &&
                                    ImPlot::BeginPlot("FFT Magnitude", ImVec2(-1, 240))) {
                                    ImPlot::SetupAxis(ImAxis_X1, "Frequency (Hz)");
                                    ImPlot::SetupAxis(ImAxis_Y1,
                                                      use_db_scale ? "Magnitude (dB)"
                                                                   : "Magnitude");
                                    ImPlot::SetupAxisScale(ImAxis_X1, ImPlotScale_Log10);
                                    ImPlot::PlotLine(mag_label, freq_view, mag_plot, plot_count);

                                    int peak_idx = 1;
                                    double peak_val = mag_view[1];
                                    for (int i = 2; i < fft_points; ++i) {
                                        if (mag_view[i] > peak_val) {
                                            peak_val = mag_view[i];
                                            peak_idx = i;
                                        }
                                    }
                                    double peak_freq = fft_freq[peak_idx];
                                    ImPlot::Annotation(peak_freq,
                                                       peak_val,
                                                       ImVec4(1, 1, 0, 1),
                                                       ImVec2(10, -10),
                                                       true,
                                                       "Peak: %.2f GHz",
                                                       peak_freq * 1e-9);

                                    double sim_freq_marker = sim->freq;
                                    ImPlot::DragLineX(1, &sim_freq_marker, ImVec4(1, 0, 0, 1));

                                    ImPlot::EndPlot();
                                }

                                if (plot_count > 0 &&
                                    ImPlot::BeginPlot("FFT Phase", ImVec2(-1, 180))) {
                                    ImPlot::SetupAxis(ImAxis_X1, "Frequency (Hz)");
                                    ImPlot::SetupAxis(ImAxis_Y1, "Phase (deg)");
                                    ImPlot::SetupAxisScale(ImAxis_X1, ImPlotScale_Log10);
                                    ImPlot::PlotLine("Phase", freq_view, phase_plot, plot_count);
                                    ImPlot::EndPlot();
                                }

                                if (ImGui::Button("Export FFT to CSV")) {
                                    FILE* fp = fopen("fft_export.csv", "w");
                                    if (fp) {
                                        fprintf(fp, "# FFT Export\n");
                                        fprintf(fp, "# Center frequency: %.12e Hz\n", sim->freq);
                                        fprintf(fp,
                                                "Frequency(Hz),Magnitude,Magnitude(dB),Phase(deg)\n");
                                        for (int i = 0; i < fft_points; ++i) {
                                            double mag_db = 20.0 * std::log10(fft_mag[i] + eps);
                                            fprintf(fp,
                                                    "%.12e,%.12e,%.12e,%.12e\n",
                                                    fft_freq[i],
                                                    fft_mag[i],
                                                    mag_db,
                                                    fft_phase[i]);
                                        }
                                        fclose(fp);
                                        ui_log_add(&app, "FFT exported: fft_export.csv");
                                    } else {
                                        ui_log_add(&app, "Failed to export FFT");
                                    }
                                }
                            } else {
                                ImGui::TextUnformatted("FFT buffer too small");
                            }
                        } else {
                            ImGui::TextUnformatted("No FFT data available");
                        }
                        ImGui::EndTabItem();
                    }
                    ImGui::EndTabBar();
                }
            }
            ImGui::End();
        }

        if (app.show_log_panel) {
            draw_log_panel(&app);
        }

        if (app.show_measurement_history) {
            draw_measurement_history_panel(&app);
        }

        // Print Composer as a standalone (non-dockable) window
        if (app.show_print_composer) {
            ImGuiViewport* main_viewport = ImGui::GetMainViewport();
            ImGui::SetNextWindowSize(ImVec2(960.0f, 540.0f), ImGuiCond_FirstUseEver);
            ImGui::SetNextWindowPos(ImVec2(main_viewport->Pos.x + main_viewport->Size.x * 0.5f,
                                           main_viewport->Pos.y + main_viewport->Size.y * 0.5f),
                                    ImGuiCond_FirstUseEver,
                                    ImVec2(0.5f, 0.5f));
            ImGuiWindowFlags composer_flags = ImGuiWindowFlags_NoDocking | ImGuiWindowFlags_NoCollapse;
            if (ImGui::Begin("Print Composer", &app.show_print_composer, composer_flags)) {
                draw_print_composer_contents(&app, render->renderer, sim, &ui.scope, render);
            }
            ImGui::End();
        }

        if (app.annotation_mode) {
            ImGui::OpenPopup("AddAnnotation");
            app.annotation_mode = false;
        }
        bool annotation_popup_open = ImGui::BeginPopup("AddAnnotation");
        if (annotation_popup_open) {
            ImGui::InputText("Text", app.temp_annotation.text, IM_ARRAYSIZE(app.temp_annotation.text));
            ImGui::ColorEdit3("Color", (float*)&app.temp_annotation.color);
            ImGui::SliderFloat("Size", &app.temp_annotation.font_size, 8.0f, 28.0f, "%.0f px");
            if (ImGui::Button("Add", ImVec2(120, 0))) {
                app.measurements.annotations.push_back(app.temp_annotation);
                ImGui::CloseCurrentPopup();
                app.annotation_mode = false;
                ui_log_add(&app, "Annotation added");
            }
            ImGui::SameLine();
            if (ImGui::Button("Cancel", ImVec2(120, 0))) {
                ImGui::CloseCurrentPopup();
                app.annotation_mode = false;
            }
            if (ImGui::IsPopupOpen("AddAnnotation", ImGuiPopupFlags_AnyPopupId)) {
                ImGui::EndPopup();
            }
        }

        if (app.request_rebootstrap) {
            const char* restart_msg =
                (app.rebootstrap_message[0] != '\0') ? app.rebootstrap_message
                                                     : "Rebooted simulation";
            if (rebootstrap_simulation(&wizard.cfg, &ui.bootstrap, &sim, &ui.scope, ui.scale)) {
                for (int i = 0; i < 4; ++i) {
                    int tmp_scale = (int)std::lround(kDefaultViewportZoom);
                    if (tmp_scale < 1) tmp_scale = 1;
                    reset_view_transform(&app.viewports[i], render, sim, &tmp_scale, kDefaultViewportZoom);
                }
                ui.scale = (int)std::lround(kDefaultViewportZoom);
                if (ui.scale < 1) ui.scale = 1;
                ui.width = sim->nx * ui.scale;
                ui.height = sim->ny * ui.scale;
                if (ui.width < kMinWindowWidth) ui.width = kMinWindowWidth;
                if (ui.height < kMinWindowHeight) ui.height = kMinWindowHeight;
                SDL_SetWindowSize(render->window, ui.width, ui.height);
                app.window_width = ui.width;
                app.window_height = ui.height;
                reapply_all_sources(sim, &wizard);
                ui_log_add(&app, "%s", restart_msg);
            } else {
                ui_log_add(&app, "Failed to rebootstrap simulation");
            }
            app.request_rebootstrap = false;
            app.rebootstrap_message[0] = '\0';
        }

        ImGui::SetNextWindowPos(ImVec2(main_viewport->Pos.x,
                                      main_viewport->Pos.y + main_viewport->Size.y - status_bar_h));
        ImGui::SetNextWindowSize(ImVec2(main_viewport->Size.x, status_bar_h));
        ImGuiWindowFlags status_flags = ImGuiWindowFlags_NoTitleBar |
                                        ImGuiWindowFlags_NoResize |
                                        ImGuiWindowFlags_NoMove |
                                        ImGuiWindowFlags_NoScrollbar |
                                        ImGuiWindowFlags_NoDocking |
                                        ImGuiWindowFlags_NoSavedSettings |
                                        ImGuiWindowFlags_NoCollapse;
        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(8.0f, 4.0f));
        ImGui::PushStyleColor(ImGuiCol_WindowBg, ImVec4(0.08f, 0.08f, 0.09f, 1.0f));
        if (ImGui::Begin("StatusBarOverlay", nullptr, status_flags)) {
            double sim_time_ns = sim ? (sim->timestep * sim->dt * 1e9) : 0.0;
            ImGui::Text("Step: %d | Time: %.2f ns | FPS: %.0f",
                        sim ? sim->timestep : 0,
                        sim_time_ns,
                        ui.fps_avg);
            ImGui::SameLine();
            ImGui::SetCursorPosX(ImGui::GetContentRegionAvail().x + ImGui::GetStyle().WindowPadding.x - 260.0f);
            ViewportInstance* active_vp = ensure_active_viewport(&app);
            float status_zoom = active_vp ? active_vp->zoom : app.viewport_zoom;
            float status_pan_x = active_vp ? active_vp->pan_x : app.viewport_pan_x;
            float status_pan_y = active_vp ? active_vp->pan_y : app.viewport_pan_y;
            ImGui::Text("Zoom: %.1fx | Pan: (%.0f, %.0f)",
                        status_zoom,
                        status_pan_x,
                        status_pan_y);
        }
        ImGui::End();
        ImGui::PopStyleColor();
        ImGui::PopStyleVar();

        // Help overlay (F1)
        if (ui.show_help_overlay) {
            ImGui::SetNextWindowSize(ImVec2(600.0f, 400.0f), ImGuiCond_FirstUseEver);
            ImGui::SetNextWindowPos(ImVec2(io.DisplaySize.x * 0.5f, io.DisplaySize.y * 0.5f),
                                    ImGuiCond_Appearing,
                                    ImVec2(0.5f, 0.5f));
            ImGui::PushStyleColor(ImGuiCol_WindowBg, ImVec4(0.08f, 0.08f, 0.10f, 1.0f));
            ImGui::PushStyleColor(ImGuiCol_ChildBg, ImVec4(0.08f, 0.08f, 0.10f, 1.0f));
            ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 6.0f);
            ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 1.0f);
            bool help_open = ImGui::Begin("Keyboard Shortcuts & Help",
                                          &ui.show_help_overlay,
                                          ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoDocking);
            if (help_open) {
                if (ImGui::BeginTabBar("HelpTabs")) {
                    if (ImGui::BeginTabItem("Shortcuts")) {
                        ImGui::TextUnformatted("File Operations");
                        ImGui::Separator();
                        ImGui::Columns(2, "file_ops_cols", false);
                        ImGui::SetColumnWidth(0, 140.0f);
                        ImGui::TextUnformatted("Ctrl+S");
                        ImGui::NextColumn();
                        ImGui::TextUnformatted("Save configuration");
                        ImGui::NextColumn();
                        ImGui::TextUnformatted("F2");
                        ImGui::NextColumn();
                        ImGui::TextUnformatted("Save screenshot");
                        ImGui::NextColumn();
                        ImGui::TextUnformatted("F3");
                        ImGui::NextColumn();
                        ImGui::TextUnformatted("Export scope FFT");
                        ImGui::NextColumn();
                        ImGui::TextUnformatted("F5");
                        ImGui::NextColumn();
                        ImGui::TextUnformatted("Load waveguide preset");
                        ImGui::NextColumn();
                        ImGui::TextUnformatted("F6");
                        ImGui::NextColumn();
                        ImGui::TextUnformatted("Load CPW filter preset");
                        ImGui::Columns(1);

                        ImGui::Separator();
                        ImGui::TextWrapped("Workflow:");
                        ImGui::BulletText(
                            "Direct manipulation: Paint materials (M/U/I/O/P), drag sources with mouse");
                        ImGui::BulletText(
                            "Presets: F5 (waveguide), F6 (CPW filter)");
                        ImGui::BulletText(
                            "Save/Load: Ctrl+S saves to configs/saved_config.json");
                        ImGui::BulletText(
                            "Materials menu \xE2\x86\x92 Material Browser to select materials");
                        ImGui::BulletText(
                            "Numpad 1-8: Quick-select materials");
                        ImGui::BulletText(
                            "I/O/P keys only in legacy mode (no material selected)");
                        ImGui::BulletText("Viewports: Alt+1/2/3/4 for Single/H/V/Quad; hover sets active");
                        ImGui::BulletText("Viz mode per viewport via toolbar; sync zoom/pan toggles available");
                        ImGui::BulletText("Zoom: Mouse wheel, Ctrl+= / Ctrl+-, Reset: Ctrl+0 or Home");
                        ImGui::BulletText("Pan: Middle drag or Shift+Right drag, Arrow keys (Shift = fast)");

                        ImGui::Separator();
                        ImGui::TextUnformatted("Press F1 again to close this window.");
                        ImGui::EndTabItem();
                    }
                    if (ImGui::BeginTabItem("Materials & Visualization")) {
                        ImGui::TextUnformatted("Material Library:");
                        ImGui::BulletText("Materials menu \xE2\x86\x92 Material Browser");
                        ImGui::BulletText("Select from 11 curated EM materials");
                        ImGui::BulletText("4 Metals: Copper, Gold, Silver, Aluminum");
                        ImGui::BulletText("7 Dielectrics: Air, FR4, Rogers, Teflon, Silicon, Glass, Alumina");
                        ImGui::BulletText("Each material has accurate \xCE\xB5\xE1\xB5\xBD, tan(δ), σ values");
                        ImGui::BulletText("Numpad 1-8: Quick-select materials");
                        ImGui::BulletText("I/O/P: Legacy manual mode (when no material selected)");
                        ImGui::Spacing();
                        ImGui::TextUnformatted("Material Visualization:");
                        ImGui::BulletText("E key: Cycle view modes (Field \xE2\x86\x92 Material \xE2\x86\x92 Overlay)");
                        ImGui::BulletText("View menu \xE2\x86\x92 toggles for overlay alpha, outlines, legend");
                        ImGui::BulletText("Material legend lists library materials with colors");
                        ImGui::Spacing();
                        ImGui::TextUnformatted("View Modes:");
                        ImGui::BulletText("Field: Standard Ez field visualization");
                        ImGui::BulletText("Material: Show eps distribution with material colors");
                        ImGui::BulletText("Overlay: Field + semi-transparent material layer");
                        ImGui::BulletText("Per-viewport viz: toolbar selector (Field/Material/Overlay/Magnitude)");
                        ImGui::BulletText("Layouts: Alt+1/2/3/4 (Single/Horz/Vert/Quad), hover sets active pane");
                        ImGui::BulletText("Sync: optional sync zoom/pan toggles in toolbar");
                        ImGui::Spacing();
                        ImGui::TextUnformatted("S-Parameters:");
                        ImGui::BulletText("Analysis menu \xE2\x86\x92 S-Parameters window");
                        ImGui::BulletText("Plots show S21, S11, and VSWR vs frequency");
                        ImGui::BulletText("-3 dB bandwidth markers derived from peak S21");
                        ImGui::BulletText("Export enhanced CSV with VSWR and annotations");
                        ImGui::BulletText("Smith Chart window visualizes reflection coefficients");
                        ImGui::EndTabItem();
                    }
                    ImGui::EndTabBar();
                }
            }
            ImGui::End();
            ImGui::PopStyleVar(2);
            ImGui::PopStyleColor(2);
        }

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
        // Viewport content (image + overlay toolbar)
        bool channel_na_flags[4] = {false, false, false, false};
        app.toolbar_valid = false;
        const bool block_overlay_for_popup = ImGui::IsPopupOpen("New Source", ImGuiPopupFlags_AnyPopupId);
        if (app.viewport_valid && ui.viewport_texture && !block_overlay_for_popup) {
            ImGui::SetNextWindowPos(app.viewport_pos);
            ImGui::SetNextWindowSize(app.viewport_size);
            ImGui::SetNextWindowViewport(ImGui::GetMainViewport()->ID);
            ImGuiWindowFlags overlay_flags = ImGuiWindowFlags_NoTitleBar |
                                             ImGuiWindowFlags_NoResize |
                                             ImGuiWindowFlags_NoMove |
                                             ImGuiWindowFlags_NoScrollbar |
                                             ImGuiWindowFlags_NoSavedSettings |
                                             ImGuiWindowFlags_NoDocking |
                                             ImGuiWindowFlags_NoCollapse |
                                             ImGuiWindowFlags_NoBackground;
            if (ImGui::Begin("ViewportOverlayWindow", nullptr, overlay_flags)) {
                ImGui::SetCursorPos(ImVec2(0, 0));
                ImGui::Image((ImTextureID)ui.viewport_texture, app.viewport_size);

                ViewportInstance* active_vp = ensure_active_viewport(&app);
                int active_scale = active_vp ? (int)std::lround(active_vp->zoom) : 1;
                if (active_scale < 1) active_scale = 1;

                ImDrawList* overlay_dl = ImGui::GetWindowDrawList();
                ImVec2 win_origin = ImGui::GetWindowPos();
                const char* labels[] = {"A", "B", "C", "D"};
                const char* viz_labels[] = {"Ez", "|Ez|", "Hx", "Hy", "|H|", "Sx", "Sy", "|S|", "Ex", "Ey", "Hz", "Material", "Overlay"};
                int hovered_idx = -1;
                const ImGuiIO& io = ImGui::GetIO();
                ImVec2 mp = ImGui::GetIO().MousePos;
                bool over_toolbar = false;
                if (app.toolbar_valid) {
                    float tx0 = app.toolbar_screen_min.x;
                    float ty0 = app.toolbar_screen_min.y;
                    float tx1 = tx0 + app.toolbar_screen_size.x;
                    float ty1 = ty0 + app.toolbar_screen_size.y;
                    over_toolbar = (mp.x >= tx0 && mp.x <= tx1 && mp.y >= ty0 && mp.y <= ty1);
                }
                for (int vp_idx = 0; vp_idx < 4; ++vp_idx) {
                    const ViewportInstance& vp = app.viewports[vp_idx];
                    if (!vp.valid) continue;
                    ImVec2 p0 = ImVec2(win_origin.x + vp.pos.x, win_origin.y + vp.pos.y);
                    ImVec2 p1 = ImVec2(p0.x + vp.size.x, p0.y + vp.size.y);
                    if (mp.x >= p0.x && mp.x < p1.x && mp.y >= p0.y && mp.y < p1.y) {
                        hovered_idx = vp_idx;
                    }
                    ImU32 col = (vp_idx == app.active_viewport_idx)
                                    ? IM_COL32(80, 160, 255, 255)
                                    : IM_COL32(80, 80, 80, 180);
                    overlay_dl->AddRect(p0, p1, col, 0.0f, 0, 2.0f);

                    char label_buf[64];
                    const char* viz = viz_labels[(int)vp.viz_mode];
                    std::snprintf(label_buf, sizeof(label_buf), "%s: %s", labels[vp_idx], viz);
                    ImVec2 pad(6.0f, 3.0f);
                    ImVec2 text_sz = ImGui::CalcTextSize(label_buf);
                    ImVec2 l0 = ImVec2(p0.x + 8.0f, p0.y + 8.0f);
                    ImVec2 l1 = ImVec2(l0.x + text_sz.x + pad.x * 2.0f, l0.y + text_sz.y + pad.y * 2.0f);
                    overlay_dl->AddRectFilled(l0, l1, IM_COL32(0, 0, 0, 180), 3.0f);
                    overlay_dl->AddText(ImVec2(l0.x + pad.x, l0.y + pad.y),
                                        IM_COL32(230, 230, 230, 255),
                                        label_buf);
                    if (channel_na_flags[vp_idx]) {
                        ImVec2 warn_pos = ImVec2(p0.x + 10.0f, p0.y + 30.0f);
                        ImVec2 b0 = ImVec2(warn_pos.x - 4.0f, warn_pos.y - 4.0f);
                        ImVec2 b1 = ImVec2(warn_pos.x + 200.0f, warn_pos.y + 22.0f);
                        overlay_dl->AddRectFilled(b0, b1, IM_COL32(30, 18, 18, 200), 4.0f);
                        overlay_dl->AddText(warn_pos, IM_COL32(255, 120, 120, 255), "Channel unavailable (2D model)");
                    }

                    // Constrain overlays to the viewport rect to avoid UI bleed
                    overlay_dl->PushClipRect(p0, p1, true);
                    int vp_scale = (int)std::lround(vp.zoom);
                    if (vp_scale < 1) vp_scale = 1;
                    ImVec2 viewport_offset = compute_viewport_offset(vp, sim, vp_scale);

                    if (app.composer_pick_region_active && ImGui::IsKeyPressed(ImGuiKey_Escape)) {
                        app.composer_pick_region_active = false;
                        app.composer_pick_region_dragging = false;
                        std::snprintf(app.composer_status, sizeof(app.composer_status), "Region pick canceled");
                    }

                    if (!ui.show_help_overlay) {
                        // Region pick overlay (composer)
                        bool picking_this_vp = app.composer_pick_region_active &&
                                               (app.composer_pick_region_viewport == vp_idx);
                        if (picking_this_vp) {
                            float local_x = io.MousePos.x - p0.x;
                            float local_y = io.MousePos.y - p0.y;
                            bool inside = (local_x >= 0.0f && local_y >= 0.0f &&
                                           local_x < vp.size.x && local_y < vp.size.y);
                            auto to_norm = [&](float lx, float ly) {
                                float fx = lx - viewport_offset.x;
                                float fy = ly - viewport_offset.y;
                                int ix = (int)std::floor(fx / (float)vp_scale);
                                int iy = (int)std::floor(fy / (float)vp_scale);
                                ix = std::clamp(ix, 0, sim->nx - 1);
                                iy = std::clamp(iy, 0, sim->ny - 1);
                                return ImVec2((float)ix / (float)sim->nx,
                                              (float)iy / (float)sim->ny);
                            };

                            if (!app.composer_pick_region_dragging && inside && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
                                app.composer_pick_region_start_norm = to_norm(local_x, local_y);
                                app.composer_pick_region_end_norm = app.composer_pick_region_start_norm;
                                app.composer_pick_region_dragging = true;
                            } else if (app.composer_pick_region_dragging && ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
                                app.composer_pick_region_end_norm = to_norm(local_x, local_y);
                            } else if (app.composer_pick_region_dragging && ImGui::IsMouseReleased(ImGuiMouseButton_Left)) {
                                app.composer_pick_region_dragging = false;
                                ImVec2 a = app.composer_pick_region_start_norm;
                                ImVec2 b = app.composer_pick_region_end_norm;
                                float x0 = std::clamp(std::min(a.x, b.x), 0.0f, 1.0f);
                                float y0 = std::clamp(std::min(a.y, b.y), 0.0f, 1.0f);
                                float x1 = std::clamp(std::max(a.x, b.x), 0.0f, 1.0f);
                                float y1 = std::clamp(std::max(a.y, b.y), 0.0f, 1.0f);
                                const float min_delta = 1.0f / std::max(4.0f, (float)std::min(sim->nx, sim->ny));
                                if (x1 - x0 < min_delta) x1 = x0 + min_delta;
                                if (y1 - y0 < min_delta) y1 = y0 + min_delta;
                                if (x1 > 1.0f) x1 = 1.0f;
                                if (y1 > 1.0f) y1 = 1.0f;

                                bool updated = false;
                                if (app.composer_pick_region_page >= 0 &&
                                    app.composer_pick_region_page < (int)app.composer_pages.size()) {
                                    ComposerPage& pg = app.composer_pages[app.composer_pick_region_page];
                                    if (app.composer_pick_region_target_item >= 0) {
                                        for (auto& it : pg.items) {
                                            if (it.id == app.composer_pick_region_target_item &&
                                                it.type == COMPOSER_REGION) {
                                                it.region_norm = ImVec4(x0, y0, x1, y1);
                                                it.viewport_idx = app.composer_pick_region_viewport;
                                                updated = true;
                                                break;
                                            }
                                        }
                                    }
                                    if (!updated) {
                                        float region_w = x1 - x0;
                                        float region_h = y1 - y0;
                                        float aspect = region_h > 1e-6f ? (region_w / region_h) : 1.0f;
                                        float target_w = pg.res_w * 0.45f;
                                        float target_h = target_w / aspect;
                                        if (target_h > pg.res_h * 0.8f) {
                                            target_h = pg.res_h * 0.8f;
                                            target_w = target_h * aspect;
                                        }
                                        ImVec2 pos(pg.res_w * 0.05f, pg.res_h * 0.1f);
                                        composer_add_item(&app,
                                                          pg,
                                                          COMPOSER_REGION,
                                                          app.composer_pick_region_viewport,
                                                          pos,
                                                          ImVec2(target_w, target_h));
                                        pg.items.back().region_norm = ImVec4(x0, y0, x1, y1);
                                        updated = true;
                                    }
                                }
                                app.composer_pick_region_active = false;
                                std::snprintf(app.composer_status,
                                              sizeof(app.composer_status),
                                              updated ? "Region captured (viewport %d)" : "Region capture failed",
                                              app.composer_pick_region_viewport + 1);
                            }

                            if (app.composer_pick_region_dragging || picking_this_vp) {
                                ImVec2 a = app.composer_pick_region_dragging ? app.composer_pick_region_start_norm
                                                                             : app.composer_pick_region_start_norm;
                                ImVec2 b = app.composer_pick_region_dragging ? app.composer_pick_region_end_norm
                                                                             : app.composer_pick_region_end_norm;
                                float x0_px = p0.x + viewport_offset.x + a.x * (float)sim->nx * (float)vp_scale;
                                float y0_px = p0.y + viewport_offset.y + a.y * (float)sim->ny * (float)vp_scale;
                                float x1_px = p0.x + viewport_offset.x + b.x * (float)sim->nx * (float)vp_scale;
                                float y1_px = p0.y + viewport_offset.y + b.y * (float)sim->ny * (float)vp_scale;
                                ImVec2 rp0(std::min(x0_px, x1_px), std::min(y0_px, y1_px));
                                ImVec2 rp1(std::max(x0_px, x1_px), std::max(y0_px, y1_px));
                                overlay_dl->AddRect(rp0, rp1, IM_COL32(0, 200, 255, 255), 0.0f, 0, 2.0f);
                                overlay_dl->AddRectFilled(rp0, rp1, IM_COL32(0, 200, 255, 50));
                            }
                        }

                        const ImU32 src_col = IM_COL32(255, 255, 255, 230);
                        for (int k = 0; k < MAX_SRC; ++k) {
                            const Source& s = sim->sources[k];
                            if (!s.active) continue;
                            float sx = p0.x + viewport_offset.x + ((float)s.ix + 0.5f) * (float)vp_scale;
                            float sy = p0.y + viewport_offset.y + ((float)s.iy + 0.5f) * (float)vp_scale;
                            char label[16];
                            std::snprintf(label, sizeof(label), "%d", k);
                            overlay_dl->AddText(ImVec2(sx + 6.0f, sy - 6.0f), src_col, label);
                            if (ui.dragging_source && k == ui.dragged_source_idx) {
                                float radius = 10.0f;
                                overlay_dl->AddCircle(ImVec2(sx, sy),
                                                      radius,
                                                      IM_COL32(255, 200, 0, 200),
                                                      16,
                                                      3.0f);
                            }
                        }

                        const ImU32 block_col = IM_COL32(255, 255, 0, 160);
                        const ImU32 block_sel_col = IM_COL32(0, 255, 128, 200);
                        int rect_count = wizard.cfg.material_rect_count;
                        if (rect_count < 0) rect_count = 0;
                        if (rect_count > CONFIG_MAX_MATERIAL_RECTS) rect_count = CONFIG_MAX_MATERIAL_RECTS;
                        const Material* overlay_sel_mat = nullptr;
                        if (app.selected_material_id >= 0) {
                            overlay_sel_mat = material_library_get_by_id(app.selected_material_id);
                        }
                        for (int i = 0; i < rect_count; ++i) {
                            const MaterialRectSpec& r = wizard.cfg.material_rects[i];
                            float x0 = p0.x + viewport_offset.x +
                                       (float)(r.x0 * (double)sim->nx * (double)vp_scale);
                            float x1 = p0.x + viewport_offset.x +
                                       (float)(r.x1 * (double)sim->nx * (double)vp_scale);
                            float y0 = p0.y + viewport_offset.y +
                                       (float)(r.y0 * (double)sim->ny * (double)vp_scale);
                            float y1 = p0.y + viewport_offset.y +
                                       (float)(r.y1 * (double)sim->ny * (double)vp_scale);
                            ImVec2 b0(x0, y0);
                            ImVec2 b1(x1, y1);
                            bool mat_match = overlay_sel_mat && rect_matches_material(r, overlay_sel_mat);
                            ImU32 bcol = block_col;
                            if (i == app.selected_block) {
                                bcol = block_sel_col;
                            } else if (mat_match) {
                                bcol = IM_COL32(0, 200, 255, 200);
                            }
                            overlay_dl->AddRect(b0, b1, bcol, 0.0f, 0, 1.5f);
                            char blabel[16];
                            std::snprintf(blabel, sizeof(blabel), "B%d", i);
                            overlay_dl->AddText(ImVec2(x0 + 4.0f, y0 + 4.0f), bcol, blabel);
                        }

                        // Block placement preview (click-drag)
                        if (app.placing_block && app.block_first_set && app.active_viewport_idx == vp_idx) {
                            float local_x = io.MousePos.x - p0.x;
                            float local_y = io.MousePos.y - p0.y;
                            if (local_x >= 0.0f && local_y >= 0.0f &&
                                local_x < vp.size.x && local_y < vp.size.y) {
                                float field_x = local_x - viewport_offset.x;
                                float field_y = local_y - viewport_offset.y;
                                int ix = (int)(field_x / (float)vp_scale);
                                int iy = (int)(field_y / (float)vp_scale);
                                if (ix >= 0 && ix < sim->nx && iy >= 0 && iy < sim->ny) {
                                    int i0 = app.block_first_i;
                                    int j0 = app.block_first_j;
                                    int i1 = ix;
                                    int j1 = iy;
                                    if (i1 < i0) std::swap(i0, i1);
                                    if (j1 < j0) std::swap(j0, j1);
                                    float x0 = p0.x + viewport_offset.x + (float)i0 * (float)vp_scale;
                                    float x1 = p0.x + viewport_offset.x + ((float)i1 + 1.0f) * (float)vp_scale;
                                    float y0 = p0.y + viewport_offset.y + (float)j0 * (float)vp_scale;
                                    float y1 = p0.y + viewport_offset.y + ((float)j1 + 1.0f) * (float)vp_scale;
                                    overlay_dl->AddRect(ImVec2(x0, y0), ImVec2(x1, y1),
                                                        IM_COL32(0, 200, 255, 255), 0.0f, 0, 2.0f);
                                    overlay_dl->AddRectFilled(ImVec2(x0, y0), ImVec2(x1, y1),
                                                              IM_COL32(0, 200, 255, 40));
                                }
                            }
                        }

                        // Preview marker for toolbar source tool
                        if (app.placing_source && app.active_viewport_idx == vp_idx) {
                            float local_x = io.MousePos.x - p0.x;
                            float local_y = io.MousePos.y - p0.y;
                            if (local_x >= 0.0f && local_y >= 0.0f &&
                                local_x < vp.size.x && local_y < vp.size.y) {
                                float field_x = local_x - viewport_offset.x;
                                float field_y = local_y - viewport_offset.y;
                                int ix = (int)(field_x / (float)vp_scale);
                                int iy = (int)(field_y / (float)vp_scale);
                                if (ix >= 0 && ix < sim->nx && iy >= 0 && iy < sim->ny) {
                                    float cx = p0.x + viewport_offset.x +
                                               ((float)ix + 0.5f) * (float)vp_scale;
                                    float cy = p0.y + viewport_offset.y +
                                               ((float)iy + 0.5f) * (float)vp_scale;
                                    float radius = 6.0f * (float)vp_scale * 0.25f;
                                    ImU32 col_src = IM_COL32(120, 255, 120, 230);
                                    overlay_dl->AddCircleFilled(ImVec2(cx, cy), radius, col_src, 24);
                                    overlay_dl->AddCircle(ImVec2(cx, cy),
                                                          radius + 2.0f,
                                                          IM_COL32(0, 0, 0, 200),
                                                          24,
                                                          1.5f);
                                }
                            }
                        }

                        if (ui.paint_mode && app.active_viewport_idx == vp_idx) {
                            float local_x = io.MousePos.x - p0.x;
                            float local_y = io.MousePos.y - p0.y;
                            if (local_x >= 0.0f && local_y >= 0.0f &&
                                local_x < vp.size.x && local_y < vp.size.y) {
                                float field_x = local_x - viewport_offset.x;
                                float field_y = local_y - viewport_offset.y;
                                int ix = (int)(field_x / (float)vp_scale);
                                int iy = (int)(field_y / (float)vp_scale);
                                if (ix >= 0 && ix < sim->nx && iy >= 0 && iy < sim->ny) {
                                    float cx = p0.x + viewport_offset.x +
                                               ((float)ix + 0.5f) * (float)vp_scale;
                                    float cy = p0.y + viewport_offset.y +
                                               ((float)iy + 0.5f) * (float)vp_scale;
                                    float radius = (float)ui.paint_brush_size * (float)vp_scale;
                                    ImU32 col_p = IM_COL32(255, 255, 0, 180);
                                    if (ui.paint_material_id >= 0) {
                                        const Material* mat = material_library_get_by_id(ui.paint_material_id);
                                        if (mat) {
                                            col_p = IM_COL32(mat->color_r, mat->color_g, mat->color_b, 200);
                                        }
                                    } else {
                                        if (ui.paint_material_type == 0) {
                                            col_p = IM_COL32(255, 80, 80, 200);
                                        } else if (ui.paint_material_type == 1) {
                                            col_p = IM_COL32(80, 160, 255, 200);
                                        } else {
                                            col_p = IM_COL32(120, 255, 120, 200);
                                        }
                                    }
                                    overlay_dl->AddCircle(ImVec2(cx, cy), radius, col_p, 32, 1.5f);
                                }
                            }
                        }
                    }
                    overlay_dl->PopClipRect();
                }

                if (!over_toolbar &&
                    hovered_idx >= 0 &&
                    ImGui::IsWindowHovered(ImGuiHoveredFlags_ChildWindows)) {
                    app.active_viewport_idx = hovered_idx;
                    active_vp = ensure_active_viewport(&app);
                    active_scale = active_vp ? (int)std::lround(active_vp->zoom) : active_scale;
                    if (active_scale < 1) active_scale = 1;
                }


                const float toolbar_w = 260.0f;
                const float toolbar_h = 90.0f;
                bool viewport_hovered = ImGui::IsWindowHovered(ImGuiHoveredFlags_ChildWindows |
                                                               ImGuiHoveredFlags_AllowWhenBlockedByPopup |
                                                               ImGuiHoveredFlags_AllowWhenBlockedByActiveItem);
                float toolbar_alpha = viewport_hovered ? 1.0f : 0.35f;
                ImVec2 toolbar_pos;
                if (active_vp) {
                    toolbar_pos = ImVec2(active_vp->pos.x + active_vp->size.x - toolbar_w - 12.0f,
                                         active_vp->pos.y + 12.0f);
                } else {
                    toolbar_pos = ImVec2(app.viewport_size.x - toolbar_w - 12.0f,
                                         12.0f);
                }
                if (toolbar_pos.x < 0.0f) toolbar_pos.x = 0.0f;
                if (toolbar_pos.y < 0.0f) toolbar_pos.y = 0.0f;
                app.toolbar_screen_min = ImVec2(app.viewport_pos.x + toolbar_pos.x,
                                                app.viewport_pos.y + toolbar_pos.y);
                app.toolbar_screen_size = ImVec2(toolbar_w, toolbar_h);
                app.toolbar_valid = true;
                ImGui::SetCursorPos(toolbar_pos);
                ImVec4 toolbar_bg(0.08f, 0.08f, 0.10f, 0.9f * toolbar_alpha);
                ImGui::PushStyleColor(ImGuiCol_ChildBg, toolbar_bg);
                ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(10.0f, 8.0f));
                ImGui::PushStyleVar(ImGuiStyleVar_Alpha, 0.75f + 0.25f * toolbar_alpha);
                if (ImGui::BeginChild("ViewportToolbar",
                                      ImVec2(toolbar_w, toolbar_h),
                                      true,
                                      ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoSavedSettings)) {
                    if (ImGui::Button("Cfg", ImVec2(36.0f, 0.0f))) {
                        ImGui::OpenPopup("ViewportCfgPopup");
                    }
                    bool cfg_popup_open = ImGui::BeginPopup("ViewportCfgPopup");
                    if (cfg_popup_open) {
                        if (active_vp) {
                            const char* viz_options[] = {"Ez", "|Ez|", "Hx", "Hy", "|H|", "Sx", "Sy", "|S|", "Ex (n/a)", "Ey (n/a)", "Hz (n/a)", "Material", "Overlay"};
                            int v = (int)active_vp->viz_mode;
                            if (ImGui::Combo("Channel", &v, viz_options, IM_ARRAYSIZE(viz_options))) {
                                active_vp->viz_mode = (ViewportViz)v;
                            }
                            ImGui::Separator();
                            ImGui::Checkbox("Grid", &active_vp->show_grid);
                            ImGui::Checkbox("Sources", &active_vp->show_sources);
                            ImGui::Checkbox("Vectors", &active_vp->show_vectors);
                        }
                        ImGui::Separator();
                        ImGui::Checkbox("Sync Zoom", &app.sync_zoom);
                        ImGui::Checkbox("Sync Pan", &app.sync_pan);
                        if (ImGui::IsPopupOpen("ViewportCfgPopup", ImGuiPopupFlags_AnyPopupId)) {
                            ImGui::EndPopup();
                        }
                    }
                }
                ImVec2 focus = active_vp ? ImVec2(active_vp->size.x * 0.5f, active_vp->size.y * 0.5f)
                                         : ImVec2(app.viewport_size.x * 0.5f, app.viewport_size.y * 0.5f);
                ImGui::TextUnformatted("View");
                ImGui::PushButtonRepeat(true);
                if (ImGui::Button("-", ImVec2(26.0f, 0.0f))) {
                    if (active_vp) {
                        apply_zoom_at_point(active_vp, render, sim, &active_scale, focus.x, focus.y, 0.9f, false);
                        sync_zoom_from(&app, *active_vp);
                        ui.scale = active_scale;
                        show_zoom_hud(&app, active_vp->zoom);
                    }
                }
                ImGui::SameLine();
                if (ImGui::Button("Fit", ImVec2(50.0f, 0.0f))) {
                    if (app.viewport_valid && sim && active_vp) {
                        float fit_scale_x = active_vp->size.x / (float)sim->nx;
                        float fit_scale_y = active_vp->size.y / (float)sim->ny;
                        float fit_zoom = std::max(0.5f, std::min(fit_scale_x, fit_scale_y));
                        active_vp->zoom = fit_zoom;
                        active_scale = (int)std::lround(fit_zoom);
                        if (active_scale < 1) active_scale = 1;
                        render->scale = active_scale;
                        active_vp->pan_x = 0.0f;
                        active_vp->pan_y = 0.0f;
                        clamp_pan_offset(active_vp, sim, active_scale);
                        if (app.sync_zoom) {
                            for (int i = 0; i < 4; ++i) {
                                if (!app.viewports[i].valid) continue;
                                app.viewports[i].zoom = active_vp->zoom;
                                app.viewports[i].pan_x = active_vp->pan_x;
                                app.viewports[i].pan_y = active_vp->pan_y;
                            }
                        }
                        ui.scale = active_scale;
                        app.hud_zoom_value = active_vp->zoom;
                        app.hud_pan_value = ImVec2(active_vp->pan_x, active_vp->pan_y);
                        app.hud_zoom_timer = 1.0f;
                        app.hud_pan_timer = 1.0f;
                    }
                }
                ImGui::SameLine();
                if (ImGui::Button("1:1", ImVec2(40.0f, 0.0f))) {
                    if (app.viewport_valid && sim && active_vp) {
                        active_vp->zoom = 1.0f;
                        active_scale = 1;
                        render->scale = active_scale;
                        active_vp->pan_x = 0.0f;
                        active_vp->pan_y = 0.0f;
                        clamp_pan_offset(active_vp, sim, active_scale);
                        ui.scale = active_scale;
                        app.hud_zoom_value = active_vp->zoom;
                        app.hud_pan_value = ImVec2(active_vp->pan_x, active_vp->pan_y);
                        app.hud_zoom_timer = 1.0f;
                        app.hud_pan_timer = 1.0f;
                    }
                }
                ImGui::SameLine();
                if (ImGui::Button("Reset", ImVec2(60.0f, 0.0f))) {
                    if (active_vp) {
                        reset_view_transform(active_vp, render, sim, &active_scale, kDefaultViewportZoom);
                        clamp_pan_offset(active_vp, sim, active_scale);
                        ui.scale = active_scale;
                        app.hud_zoom_value = active_vp->zoom;
                        app.hud_pan_value = ImVec2(active_vp->pan_x, active_vp->pan_y);
                        app.hud_zoom_timer = 1.0f;
                        app.hud_pan_timer = 1.0f;
                    }
                }
                ImGui::SameLine();
                if (ImGui::Button("+", ImVec2(26.0f, 0.0f))) {
                    if (active_vp) {
                        apply_zoom_at_point(active_vp, render, sim, &active_scale, focus.x, focus.y, 1.1f, false);
                        sync_zoom_from(&app, *active_vp);
                        ui.scale = active_scale;
                        show_zoom_hud(&app, active_vp->zoom);
                    }
                }
                ImGui::PopButtonRepeat();

                ImGui::Spacing();
                ImGui::Separator();
                ImGui::Spacing();

                auto toggle_button = [&](const char* label, bool* value, const ImVec4& on_col) {
                    bool is_on = value ? *value : false;
                    if (!value) {
                        ImGui::BeginDisabled();
                    }
                    ImVec4 off_col(0.16f, 0.16f, 0.18f, 0.7f);
                    ImVec4 off_hover(0.20f, 0.20f, 0.24f, 0.8f);
                    ImVec4 off_active(0.24f, 0.24f, 0.28f, 0.9f);
                    auto clamp_color = [](const ImVec4& c, float delta) {
                        return ImVec4(std::clamp(c.x + delta, 0.0f, 1.0f),
                                      std::clamp(c.y + delta, 0.0f, 1.0f),
                                      std::clamp(c.z + delta, 0.0f, 1.0f),
                                      c.w);
                    };
                    ImVec4 on_hover = clamp_color(on_col, 0.05f);
                    ImVec4 on_active = clamp_color(on_col, 0.08f);
                    ImGui::PushStyleColor(ImGuiCol_Button, is_on ? on_col : off_col);
                    ImGui::PushStyleColor(ImGuiCol_ButtonHovered, is_on ? on_hover : off_hover);
                    ImGui::PushStyleColor(ImGuiCol_ButtonActive, is_on ? on_active : off_active);
                    bool clicked = ImGui::Button(label, ImVec2(70.0f, 0.0f));
                    ImGui::PopStyleColor(3);
                    if (clicked && value) {
                        *value = !*value;
                        is_on = *value;
                    }
                    if (!value) {
                        ImGui::EndDisabled();
                    }
                };

                toggle_button("Grid",
                              active_vp ? &active_vp->show_grid : nullptr,
                              ImVec4(0.16f, 0.35f, 0.22f, 0.9f));
                ImGui::SameLine();
                toggle_button("Axis", &app.show_axis_overlay, ImVec4(0.20f, 0.32f, 0.50f, 0.9f));
                ImGui::SameLine();
                if (ImGui::Button("Center", ImVec2(70.0f, 0.0f))) {
                    if (app.viewport_valid && sim && active_vp) {
                        active_vp->pan_x = 0.0f;
                        active_vp->pan_y = 0.0f;
                        clamp_pan_offset(active_vp, sim, active_scale);
                        sync_pan_from(&app, *active_vp);
                        show_pan_hud(&app, *active_vp);
                    }
                }
                ImGui::SameLine();
                ImGui::TextDisabled("|");
                ImGui::SameLine();

                ImVec2 offset = active_vp ? compute_viewport_offset(*active_vp, sim, active_scale)
                                          : ImVec2(0.0f, 0.0f);
                int mx = 0;
                int my = 0;
                SDL_GetMouseState(&mx, &my);
                float local_x = active_vp ? (float)mx - (app.viewport_pos.x + active_vp->pos.x) : -1.0f;
                float local_y = active_vp ? (float)my - (app.viewport_pos.y + active_vp->pos.y) : -1.0f;
                if (active_vp &&
                    local_x >= 0.0f && local_x < active_vp->size.x &&
                    local_y >= 0.0f && local_y < active_vp->size.y) {
                    float field_x = local_x - offset.x;
                    float field_y = local_y - offset.y;
                    int ix = (int)(field_x / (float)active_scale);
                    int iy = (int)(field_y / (float)active_scale);
                    if (ix >= 0 && ix < sim->nx && iy >= 0 && iy < sim->ny) {
                        ImGui::Text("Cell: (%d, %d)", ix, iy);
                    } else {
                        ImGui::TextUnformatted("Cell: --");
                    }
                } else {
                    ImGui::TextUnformatted("Cell: --");
                }

                ImGui::Separator();
                if (active_vp) {
                    const char* viz_options[] = {"Ez", "|Ez|", "Hx", "Hy", "|H|", "Sx", "Sy", "|S|", "Ex (n/a)", "Ey (n/a)", "Hz (n/a)", "Material", "Overlay"};
                    int v = (int)active_vp->viz_mode;
                    if (ImGui::Combo("Visualization", &v, viz_options, IM_ARRAYSIZE(viz_options))) {
                        active_vp->viz_mode = (ViewportViz)v;
                    }
                    ImGui::Checkbox("Sync Zoom", &app.sync_zoom);
                    ImGui::SameLine();
                    ImGui::Checkbox("Sync Pan", &app.sync_pan);
                }
            }
            ImGui::EndChild();
            ImGui::PopStyleVar(2);
            ImGui::PopStyleColor();

            {
                // HUD badges and overlays (local scope)
                ViewportInstance* active_vp = ensure_active_viewport(&app);
                int active_scale = active_vp ? (int)std::lround(active_vp->zoom) : 1;
                if (active_scale < 1) active_scale = 1;

                ImDrawList* dl = ImGui::GetWindowDrawList();
                ImVec2 hud_pos = active_vp ? ImVec2(app.viewport_pos.x + active_vp->pos.x + 12.0f,
                                                 app.viewport_pos.y + active_vp->pos.y + 12.0f)
                                           : ImVec2(app.viewport_pos.x + 12.0f, app.viewport_pos.y + 12.0f);
                if (app.hud_zoom_timer > 0.0f) {
                    char buf[64];
                    std::snprintf(buf, sizeof(buf), "Zoom %.2fx", app.hud_zoom_value);
                    ImU32 bg = IM_COL32(20, 20, 30, (int)(200 * app.hud_zoom_timer));
                    ImU32 fg = IM_COL32(230, 230, 240, (int)(255 * app.hud_zoom_timer));
                    ImVec2 text_sz = ImGui::CalcTextSize(buf);
                    ImVec2 pad(8.0f, 4.0f);
                    ImVec2 box_min = hud_pos;
                    ImVec2 box_max = ImVec2(hud_pos.x + text_sz.x + pad.x * 2.0f,
                                            hud_pos.y + text_sz.y + pad.y * 2.0f);
                    dl->AddRectFilled(box_min, box_max, bg, 4.0f);
                    dl->AddText(ImVec2(box_min.x + pad.x, box_min.y + pad.y), fg, buf);
                    hud_pos.y += text_sz.y + pad.y * 2.0f + 6.0f;
                }
                if (app.hud_pan_timer > 0.0f) {
                    char buf[64];
                    std::snprintf(buf, sizeof(buf), "Pan (%.0f, %.0f)", app.hud_pan_value.x, app.hud_pan_value.y);
                    ImU32 bg = IM_COL32(20, 20, 30, (int)(200 * app.hud_pan_timer));
                    ImU32 fg = IM_COL32(230, 230, 240, (int)(255 * app.hud_pan_timer));
                    ImVec2 text_sz = ImGui::CalcTextSize(buf);
                    ImVec2 pad(8.0f, 4.0f);
                    ImVec2 box_min = hud_pos;
                    ImVec2 box_max = ImVec2(hud_pos.x + text_sz.x + pad.x * 2.0f,
                                            hud_pos.y + text_sz.y + pad.y * 2.0f);
                    dl->AddRectFilled(box_min, box_max, bg, 4.0f);
                    dl->AddText(ImVec2(box_min.x + pad.x, box_min.y + pad.y), fg, buf);
                }

                // Optional axis crosshair at center
                if (app.show_axis_overlay && active_vp) {
                    ImVec2 vp_origin = ImVec2(app.viewport_pos.x + active_vp->pos.x,
                                              app.viewport_pos.y + active_vp->pos.y);
                    ImVec2 center = ImVec2(vp_origin.x + active_vp->size.x * 0.5f,
                                           vp_origin.y + active_vp->size.y * 0.5f);
                    ImU32 axis_col = IM_COL32(120, 180, 255, 100);
                    dl->AddLine(ImVec2(vp_origin.x, center.y),
                                ImVec2(vp_origin.x + active_vp->size.x, center.y),
                                axis_col, 1.0f);
                    dl->AddLine(ImVec2(center.x, vp_origin.y),
                                ImVec2(center.x, vp_origin.y + active_vp->size.y),
                                axis_col, 1.0f);
                }

                // Rulers, labels, and origin marker
                if (sim && active_vp && active_vp->show_grid) {
                    int grid_step = compute_grid_step_from_scale(active_scale);
                    if (grid_step < 1) grid_step = 1;
                    ImVec2 offset = compute_viewport_offset(*active_vp, sim, active_scale);
                    ImVec2 vp_origin = ImVec2(app.viewport_pos.x + active_vp->pos.x,
                                              app.viewport_pos.y + active_vp->pos.y);
                    float start_x_px = vp_origin.x + offset.x;
                    float start_y_px = vp_origin.y + offset.y;
                    float end_x_px = vp_origin.x + active_vp->size.x;
                    float end_y_px = vp_origin.y + active_vp->size.y;

                    if (start_x_px >= vp_origin.x - 12.0f &&
                        start_x_px <= end_x_px + 12.0f &&
                        start_y_px >= vp_origin.y - 12.0f &&
                        start_y_px <= end_y_px + 12.0f) {
                        ImU32 origin_col = IM_COL32(255, 80, 80, 220);
                        dl->AddLine(ImVec2(start_x_px - 10.0f, start_y_px),
                                    ImVec2(start_x_px + 10.0f, start_y_px),
                                    origin_col, 2.0f);
                        dl->AddLine(ImVec2(start_x_px, start_y_px - 10.0f),
                                    ImVec2(start_x_px, start_y_px + 10.0f),
                                    origin_col, 2.0f);
                    }

                    const float tick_short = 6.0f;
                    const float tick_long = 10.0f;
                    const float pad = 4.0f;
                    double cell_w_m = (sim->nx > 0) ? (sim->lx / (double)sim->nx) : 0.0;
                    double cell_h_m = (sim->ny > 0) ? (sim->ly / (double)sim->ny) : 0.0;

                    auto format_dist = [](double meters, char* out, size_t sz) {
                        if (meters >= 1.0) {
                            std::snprintf(out, sz, "%.2f m", meters);
                        } else if (meters >= 0.01) {
                            std::snprintf(out, sz, "%.1f cm", meters * 100.0);
                        } else {
                            std::snprintf(out, sz, "%.0f mm", meters * 1000.0);
                        }
                    };

                    int first_cell_x = (int)std::floor((-offset.x) / (float)active_scale);
                    int last_cell_x = (int)std::ceil((active_vp->size.x - offset.x) / (float)active_scale);
                    first_cell_x = std::max(0, first_cell_x);
                    last_cell_x = std::min(sim->nx, last_cell_x);

                    int first_cell_y = (int)std::floor((-offset.y) / (float)active_scale);
                    int last_cell_y = (int)std::ceil((active_vp->size.y - offset.y) / (float)active_scale);
                    first_cell_y = std::max(0, first_cell_y);
                    last_cell_y = std::min(sim->ny, last_cell_y);

                    for (int cx = first_cell_x - (first_cell_x % grid_step); cx <= last_cell_x; cx += grid_step) {
                        float x = vp_origin.x + offset.x + (float)cx * (float)active_scale;
                        if (x < vp_origin.x || x > end_x_px) continue;
                        bool major = ((cx / grid_step) % 5) == 0;
                        float tick = major ? tick_long : tick_short;
                        dl->AddLine(ImVec2(x, vp_origin.y),
                                    ImVec2(x, vp_origin.y + tick),
                                    IM_COL32(180, 180, 190, 190),
                                    1.0f);
                        if (major && cell_w_m > 0.0) {
                            char buf[32];
                            format_dist(cell_w_m * (double)cx, buf, sizeof(buf));
                            ImVec2 ts = ImGui::CalcTextSize(buf);
                            ImVec2 pos = ImVec2(x - ts.x * 0.5f, vp_origin.y + tick + pad);
                            dl->AddText(pos, IM_COL32(210, 210, 220, 200), buf);
                        }
                    }

                    for (int cy = first_cell_y - (first_cell_y % grid_step); cy <= last_cell_y; cy += grid_step) {
                        float y = vp_origin.y + offset.y + (float)cy * (float)active_scale;
                        if (y < vp_origin.y || y > end_y_px) continue;
                        bool major = ((cy / grid_step) % 5) == 0;
                        float tick = major ? tick_long : tick_short;
                        dl->AddLine(ImVec2(vp_origin.x, y),
                                    ImVec2(vp_origin.x + tick, y),
                                    IM_COL32(180, 180, 190, 190),
                                    1.0f);
                        if (major && cell_h_m > 0.0) {
                            char buf[32];
                            format_dist(cell_h_m * (double)cy, buf, sizeof(buf));
                            ImVec2 ts = ImGui::CalcTextSize(buf);
                            ImVec2 pos = ImVec2(vp_origin.x + tick + pad,
                                                y - ts.y * 0.5f);
                            dl->AddText(pos, IM_COL32(210, 210, 220, 200), buf);
                        }
                    }
                }

                // Area/annotation overlays
                if (sim && app.viewport_valid && active_vp) {
                    ImVec2 offset = compute_viewport_offset(*active_vp, sim, active_scale);
                    int mx = 0, my = 0;
                    SDL_GetMouseState(&mx, &my);
                    float local_x = (float)mx - (app.viewport_pos.x + active_vp->pos.x);
                    float local_y = (float)my - (app.viewport_pos.y + active_vp->pos.y);
                    bool mouse_in_view =
                        (local_x >= 0.0f && local_y >= 0.0f &&
                         local_x < active_vp->size.x && local_y < active_vp->size.y);

                    ImVec2 vp_origin = ImVec2(app.viewport_pos.x + active_vp->pos.x,
                                              app.viewport_pos.y + active_vp->pos.y);
                    auto grid_to_screen = [&](const ImVec2& g) {
                        return ImVec2(vp_origin.x + offset.x + g.x * (float)active_scale,
                                      vp_origin.y + offset.y + g.y * (float)active_scale);
                    };

                    if (app.show_area_measurements) {
                        ImU32 area_fill = IM_COL32(80, 180, 80, 80);
                        ImU32 area_line = IM_COL32(100, 255, 100, 200);
                        ImU32 vert_col = IM_COL32(255, 255, 120, 255);
                        for (const auto& a : app.measurements.areas) {
                            if (a.vertices.size() < 3) continue;
                            std::vector<ImVec2> pts;
                            pts.reserve(a.vertices.size());
                            for (const auto& v : a.vertices) pts.push_back(grid_to_screen(v));
                            dl->AddConvexPolyFilled(pts.data(), (int)pts.size(), area_fill);
                            for (size_t i = 0; i < pts.size(); ++i) {
                                size_t j = (i + 1) % pts.size();
                                dl->AddLine(pts[i], pts[j], area_line, 2.0f);
                            }
                            for (const auto& p : pts) dl->AddCircleFilled(p, 4.0f, vert_col);
                            ImVec2 centroid(0, 0);
                            for (const auto& p : pts) { centroid.x += p.x; centroid.y += p.y; }
                            centroid.x /= (float)pts.size();
                            centroid.y /= (float)pts.size();
                            char buf[96];
                            std::snprintf(buf, sizeof(buf), "%.6f m^2\n%.4f m", a.area_m2, a.perimeter_m);
                            ImVec2 ts = ImGui::CalcTextSize(buf);
                            ImVec2 pad(4.0f, 3.0f);
                            ImVec2 b0 = ImVec2(centroid.x - ts.x * 0.5f - pad.x,
                                               centroid.y - ts.y * 0.5f - pad.y);
                            ImVec2 b1 = ImVec2(centroid.x + ts.x * 0.5f + pad.x,
                                               centroid.y + ts.y * 0.5f + pad.y);
                            dl->AddRectFilled(b0, b1, IM_COL32(0, 0, 0, 200), 3.0f);
                            dl->AddText(ImVec2(b0.x + pad.x, b0.y + pad.y), IM_COL32(120, 255, 120, 255), buf);
                        }

                        if (app.area_mode) {
                            ImVec2 mouse_pos = io.MousePos;
                            float lx = mouse_pos.x - (app.viewport_pos.x + active_vp->pos.x);
                            float ly = mouse_pos.y - (app.viewport_pos.y + active_vp->pos.y);
                            ImVec2 preview = ImVec2(0, 0);
                            bool preview_valid = false;
                            if (lx >= 0 && ly >= 0 && lx < active_vp->size.x && ly < active_vp->size.y) {
                                float fx = lx - offset.x;
                                float fy = ly - offset.y;
                                int ix = (int)(fx / (float)active_scale);
                                int iy = (int)(fy / (float)active_scale);
                                if (ix >= 0 && iy >= 0 && ix < sim->nx && iy < sim->ny) {
                                    preview = ImVec2((float)ix, (float)iy);
                                    preview_valid = true;
                                }
                            }
                            std::vector<ImVec2> pts;
                            pts.reserve(app.current_area.vertices.size() + (preview_valid ? 1 : 0));
                            for (const auto& v : app.current_area.vertices) pts.push_back(grid_to_screen(v));
                            if (preview_valid) pts.push_back(grid_to_screen(preview));
                            for (size_t i = 0; i + 1 < pts.size(); ++i) {
                                dl->AddLine(pts[i], pts[i + 1], area_line, 2.0f);
                            }
                            for (const auto& p : pts) dl->AddCircleFilled(p, 5.0f, vert_col);

                            // Instruction badge
                            const char* msg = "Area: click vertices, right-click to finish, Esc to cancel";
                            ImVec2 ts = ImGui::CalcTextSize(msg);
                            ImVec2 pad(8.0f, 4.0f);
                            ImVec2 pos = ImVec2(vp_origin.x + 12.0f, vp_origin.y + 12.0f);
                            dl->AddRectFilled(pos,
                                              ImVec2(pos.x + ts.x + pad.x * 2.0f,
                                                     pos.y + ts.y + pad.y * 2.0f),
                                              IM_COL32(10, 10, 14, 200),
                                              4.0f);
                            dl->AddText(ImVec2(pos.x + pad.x, pos.y + pad.y),
                                        IM_COL32(230, 230, 240, 255),
                                        msg);
                        }
                    }

                    if (app.show_annotations) {
                        for (const auto& ann : app.measurements.annotations) {
                            if (!ann.visible) continue;
                            ImVec2 sp = grid_to_screen(ann.grid_pos);
                            ImVec2 ts = ImGui::CalcTextSize(ann.text);
                            ImVec2 pad(6.0f, 4.0f);
                            ImVec2 b0 = ImVec2(sp.x - pad.x, sp.y - pad.y);
                            ImVec2 b1 = ImVec2(sp.x + ts.x + pad.x, sp.y + ts.y + pad.y);
                            dl->AddRectFilled(b0, b1, IM_COL32(0, 0, 0, 200), 4.0f);
                            dl->AddRect(b0, b1, ImColor(ann.color), 4.0f, 0, 2.0f);
                            dl->AddText(sp, ImColor(ann.color), ann.text);
                        }
                    }
                }

                // Ruler overlays & cursor readout
                if (sim && app.viewport_valid && active_vp) {
                    ImVec2 offset = compute_viewport_offset(*active_vp, sim, active_scale);
                    int mx = 0, my = 0;
                    SDL_GetMouseState(&mx, &my);
                    float local_x = (float)mx - (app.viewport_pos.x + active_vp->pos.x);
                    float local_y = (float)my - (app.viewport_pos.y + active_vp->pos.y);
                    bool mouse_in_view =
                        (local_x >= 0.0f && local_y >= 0.0f &&
                         local_x < active_vp->size.x && local_y < active_vp->size.y);

                    ImVec2 vp_origin = ImVec2(app.viewport_pos.x + active_vp->pos.x,
                                              app.viewport_pos.y + active_vp->pos.y);
                    auto grid_to_screen = [&](const ImVec2& g) {
                        return ImVec2(vp_origin.x + offset.x + g.x * (float)active_scale,
                                      vp_origin.y + offset.y + g.y * (float)active_scale);
                    };

                    ImVec2 live_cursor_grid(0.0f, 0.0f);
                    bool cursor_on_grid = false;
                    if (mouse_in_view) {
                        float field_x = local_x - offset.x;
                        float field_y = local_y - offset.y;
                        int ix = (int)(field_x / (float)active_scale);
                        int iy = (int)(field_y / (float)active_scale);
                        if (ix >= 0 && iy >= 0 && ix < sim->nx && iy < sim->ny) {
                            live_cursor_grid = ImVec2((float)ix, (float)iy);
                            cursor_on_grid = true;
                        }
                    }

                    if (app.ruler_mode) {
                        ImU32 ruler_col = IM_COL32(255, 220, 80, 255);
                        ImU32 ruler_text = IM_COL32(255, 230, 140, 255);
                        if (app.ruler_first_point_set) {
                            ImVec2 a_grid = app.ruler_point_a;
                            ImVec2 b_grid = cursor_on_grid ? live_cursor_grid : app.ruler_point_b;
                            ImVec2 a_px = grid_to_screen(a_grid);
                            ImVec2 b_px = grid_to_screen(b_grid);
                            dl->AddLine(a_px, b_px, ruler_col, 2.0f);

                            double dx_m = ((double)b_grid.x - (double)a_grid.x) *
                                          (sim->lx / (double)sim->nx);
                            double dy_m = ((double)b_grid.y - (double)a_grid.y) *
                                          (sim->ly / (double)sim->ny);
                            double distance_m = std::sqrt(dx_m * dx_m + dy_m * dy_m);
                            double angle_deg = std::atan2(dy_m, dx_m) * 180.0 / IM_PI;
                            char buf[64];
                            std::snprintf(buf, sizeof(buf), "%.3f m @ %.1f deg", distance_m, angle_deg);
                            ImVec2 mid = ImVec2((a_px.x + b_px.x) * 0.5f, (a_px.y + b_px.y) * 0.5f);
                            ImVec2 ts = ImGui::CalcTextSize(buf);
                            ImVec2 box_min = ImVec2(mid.x - ts.x * 0.5f - 6.0f,
                                                    mid.y - ts.y * 0.5f - 4.0f);
                            ImVec2 box_max = ImVec2(mid.x + ts.x * 0.5f + 6.0f,
                                                    mid.y + ts.y * 0.5f + 4.0f);
                            dl->AddRectFilled(box_min, box_max, IM_COL32(20, 20, 20, 200), 4.0f);
                            dl->AddText(ImVec2(box_min.x + 6.0f, box_min.y + 4.0f), ruler_text, buf);
                        } else {
                            if (cursor_on_grid) {
                                ImVec2 hint_pos = grid_to_screen(live_cursor_grid);
                                dl->AddCircleFilled(hint_pos, 4.0f, ruler_col, 16);
                                dl->AddText(ImVec2(hint_pos.x + 10.0f, hint_pos.y - 6.0f),
                                            ruler_text,
                                            "Ruler: click first point (R to toggle)");
                            }
                        }
                    }

                    if (cursor_on_grid) {
                        double x_m = (double)live_cursor_grid.x * (sim->lx / (double)sim->nx);
                        double y_m = (double)live_cursor_grid.y * (sim->ly / (double)sim->ny);
                        char info[96];
                        std::snprintf(info,
                                      sizeof(info),
                                      "Cell: (%d, %d)  |  %.4f m, %.4f m",
                                      (int)live_cursor_grid.x,
                                      (int)live_cursor_grid.y,
                                      x_m,
                                      y_m);
                        ImVec2 info_sz = ImGui::CalcTextSize(info);
                        ImVec2 info_pad(8.0f, 5.0f);
                        ImVec2 rect_min = ImVec2(vp_origin.x + 12.0f,
                                                 vp_origin.y + active_vp->size.y - info_sz.y - info_pad.y * 2.0f - 12.0f);
                        ImVec2 rect_max = ImVec2(rect_min.x + info_sz.x + info_pad.x * 2.0f,
                                                 rect_min.y + info_sz.y + info_pad.y * 2.0f);
                        dl->AddRectFilled(rect_min, rect_max, IM_COL32(10, 10, 14, 200), 4.0f);
                        dl->AddText(ImVec2(rect_min.x + info_pad.x, rect_min.y + info_pad.y),
                                    IM_COL32(230, 230, 240, 255),
                                    info);

                        if (app.placing_source) {
                            const char* hint = "Source tool: left-click to place (Esc to cancel)";
                            ImVec2 hint_sz = ImGui::CalcTextSize(hint);
                            ImVec2 hint_pad(8.0f, 4.0f);
                            ImVec2 h_min = ImVec2(rect_min.x,
                                                  rect_min.y - hint_sz.y - hint_pad.y * 2.0f - 6.0f);
                            ImVec2 h_max = ImVec2(h_min.x + hint_sz.x + hint_pad.x * 2.0f,
                                                  h_min.y + hint_sz.y + hint_pad.y * 2.0f);
                            dl->AddRectFilled(h_min, h_max, IM_COL32(12, 18, 24, 220), 4.0f);
                            dl->AddText(ImVec2(h_min.x + hint_pad.x, h_min.y + hint_pad.y),
                                        IM_COL32(180, 230, 255, 255),
                                        hint);
                        }
                    }
                }

                if (app.show_context_menu) {
                    ImGui::OpenPopup("ViewportContextMenu");
                    ImGui::SetNextWindowPos(app.context_menu_pos, ImGuiCond_Always);
                    app.show_context_menu = false; // consume request
                }
                bool context_popup_open = ImGui::BeginPopup("ViewportContextMenu");
                if (context_popup_open) {
                    int cx = app.context_menu_cell_i;
                    int cy = app.context_menu_cell_j;
                    ImGui::Text("Cell (%d, %d)", cx, cy);
                    ImGui::Separator();
                    if (ui.paused && app.viewport_valid) {
                        if (ImGui::MenuItem("Save viewport snapshot (PNG)")) {
                            std::filesystem::create_directories("recordings");
                            time_t now = time(nullptr);
                            struct tm* tm_info = localtime(&now);
                            char fname[128];
                            std::snprintf(fname,
                                          sizeof(fname),
                                          "viewport_%04d%02d%02d_%02d%02d%02d.png",
                                          tm_info->tm_year + 1900,
                                          tm_info->tm_mon + 1,
                                          tm_info->tm_mday,
                                          tm_info->tm_hour,
                                          tm_info->tm_min,
                                          tm_info->tm_sec);
                            std::filesystem::path outp = std::filesystem::path("recordings") / fname;
                            SDL_Surface* snap = capture_frame(render->renderer,
                                                              (int)app.viewport_size.x,
                                                              (int)app.viewport_size.y,
                                                              1.0f);
                            if (snap) {
                                SDL_Surface* conv = SDL_ConvertSurfaceFormat(snap, SDL_PIXELFORMAT_RGBA32, 0);
                                SDL_FreeSurface(snap);
                                if (conv) {
                                    int ok = stbi_write_png(outp.string().c_str(),
                                                            conv->w,
                                                            conv->h,
                                                            4,
                                                            conv->pixels,
                                                            conv->pitch);
                                    SDL_FreeSurface(conv);
                                    if (ok == 1) {
                                        std::snprintf(app.composer_status,
                                                      sizeof(app.composer_status),
                                                      "Saved viewport snapshot: %s",
                                                      outp.string().c_str());
                                        ui_log_add(&app, "Saved viewport snapshot: %s", outp.string().c_str());
                                        std::snprintf(app.composer_last_export_path,
                                                      sizeof(app.composer_last_export_path),
                                                      "%s",
                                                      outp.parent_path().string().c_str());
                                    } else {
                                        ui_log_add(&app, "Viewport snapshot failed: %s", outp.string().c_str());
                                    }
                                }
                            }
                        }
                        ImGui::Separator();
                    }
                    if (ui.paused && ImGui::MenuItem("Save viewport snapshot (PNG)")) {
                        std::filesystem::create_directories("recordings");
                        time_t now = time(nullptr);
                        struct tm* tm_info = localtime(&now);
                        char fname[128];
                        std::snprintf(fname,
                                      sizeof(fname),
                                      "viewport_%04d%02d%02d_%02d%02d%02d.png",
                                      tm_info->tm_year + 1900,
                                      tm_info->tm_mon + 1,
                                      tm_info->tm_mday,
                                      tm_info->tm_hour,
                                      tm_info->tm_min,
                                      tm_info->tm_sec);
                        std::filesystem::path outp = std::filesystem::path("recordings") / fname;
                        SDL_Surface* snap = capture_frame(render->renderer,
                                                          (int)app.viewport_size.x,
                                                          (int)app.viewport_size.y,
                                                          1.0f);
                        if (snap) {
                            if (save_surface_png(outp, snap)) {
                                std::snprintf(app.composer_status,
                                              sizeof(app.composer_status),
                                              "Saved viewport snapshot: %s",
                                              outp.string().c_str());
                                ui_log_add(&app, "Saved viewport snapshot: %s", outp.string().c_str());
                                std::snprintf(app.composer_last_export_path,
                                              sizeof(app.composer_last_export_path),
                                              "%s",
                                              outp.parent_path().string().c_str());
                            } else {
                                ui_log_add(&app, "Viewport snapshot failed: %s", outp.string().c_str());
                            }
                            SDL_FreeSurface(snap);
                        }
                    }
                    if (ImGui::MenuItem("Add Source Here")) {
                        create_new_source_at(&wizard, sim, &app, cx, cy);
                        app.show_context_menu = false;
                    }
                    if (ImGui::MenuItem("Add Material Block Here")) {
                        create_block_at(&wizard, &ui.bootstrap, sim, &app, cx, cy);
                    }
                    ImGui::Separator();
                    if (ImGui::MenuItem("Measure Distance (R)")) {
                        app.ruler_mode = true;
                        app.ruler_first_point_set = false;
                    }
                    if (ImGui::MenuItem("Zoom to Fit")) {
                        if (app.viewport_valid && sim && active_vp) {
                            float fit_scale_x = active_vp->size.x / (float)sim->nx;
                            float fit_scale_y = active_vp->size.y / (float)sim->ny;
                            float fit_zoom = std::max(0.5f, std::min(fit_scale_x, fit_scale_y));
                            active_vp->zoom = fit_zoom;
                            active_scale = (int)std::lround(fit_zoom);
                            if (active_scale < 1) active_scale = 1;
                            render->scale = active_scale;
                            active_vp->pan_x = 0.0f;
                            active_vp->pan_y = 0.0f;
                            clamp_pan_offset(active_vp, sim, active_scale);
                            ui.scale = active_scale;
                            app.hud_zoom_value = active_vp->zoom;
                            app.hud_pan_value = ImVec2(active_vp->pan_x, active_vp->pan_y);
                            app.hud_zoom_timer = 1.0f;
                            app.hud_pan_timer = 1.0f;
                        }
                    }
                    if (app.area_mode) {
                        if (ImGui::MenuItem("Finish Area")) {
                            if (app.current_area.vertices.size() >= 3) {
                                close_area_measurement(&app, sim);
                            } else {
                                ui_log_add(&app, "Area tool: need at least 3 vertices");
                            }
                        }
                        if (ImGui::MenuItem("Cancel Area")) {
                            app.area_mode = false;
                            app.current_area.vertices.clear();
                            app.current_area.closed = false;
                            ui_log_add(&app, "Area tool: cancelled");
                        }
                    }
                    if (ImGui::MenuItem("Copy Coordinates")) {
                        char buf[64];
                        std::snprintf(buf, sizeof(buf), "(%d, %d)", cx, cy);
                        SDL_SetClipboardText(buf);
                    }
                    if (ImGui::IsPopupOpen("ViewportContextMenu", ImGuiPopupFlags_AnyPopupId)) {
                        ImGui::EndPopup();
                    }
                } else {
                    app.show_context_menu = false;
                }
            }
            ImGui::End();
        }

        app.paint_material_id = ui.paint_material_id;
        draw_material_browser(&app, &ui.paint_material_id);
        app.paint_material_id = ui.paint_material_id;
        draw_sparameter_window(&app);
        draw_smith_chart(&app);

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
