#include "menu_bar.h"

#include "capture.h"
#include "composer_render.h"
#include "input_keyboard.h"
#include "layout_theme.h"
#include "simulation_session.h"
#include "viewport.h"

#include <cstdio>
#include <cstring>
#include <filesystem>

/* Saves and frees `surf` as recordings/<prefix>_<time>.png. */
static void save_snapshot(AppState* app, SDL_Surface* surf, const char* prefix, const char* label) {
    if (!surf) return;
    std::filesystem::path outp = make_snapshot_path(prefix);
    if (save_surface_png(outp, surf)) {
        std::snprintf(app->composer_status, sizeof(app->composer_status), "Saved %s: %s", label, outp.string().c_str());
        std::snprintf(app->composer_last_export_path, sizeof(app->composer_last_export_path), "%s", outp.parent_path().string().c_str());
        ui_log_add(app, "Saved %s snapshot: %s", label, outp.string().c_str());
    }
    SDL_FreeSurface(surf);
}

static void draw_file_menu(UiSession& ui) {
    if (ImGui::BeginMenu("File")) {
        if (ImGui::MenuItem("Save Configuration...", "Ctrl+S")) {
            save_configuration(ui);
        }

        ImGui::Separator();

        if (ImGui::MenuItem("Load Waveguide Preset", "F5")) {
            load_preset(ui, "waveguide.json");
        }

        if (ImGui::MenuItem("Load Iris Filter Preset", "F6")) {
            load_preset(ui, "iris_filter.json");
        }

        ImGui::Separator();

        if (ImGui::MenuItem("Quit", "ESC")) {
            ui.running = false;
        }

        ImGui::EndMenu();
    }
}

static void draw_view_menu(UiSession& ui) {
    AppState& app = ui.app;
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
        const ViewportInstance* active_vp = ensure_active_viewport(&app);
        bool grid = active_vp && active_vp->show_grid;
        if (ImGui::MenuItem("Grid Overlay", "G", &grid)) show_grid_in_all_views(&app, grid);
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
}

void draw_layout_entries(UiSession& ui) {
    AppState& app = ui.app;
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
        ui.layout_load_requested = true;  // Dear ImGui reads a layout between two frames only
    }
}

static void draw_layout_menu(UiSession& ui) {
    if (ImGui::BeginMenu("Layout")) {
        draw_layout_entries(ui);
        ImGui::EndMenu();
    }
}

static void draw_analysis_menu(UiSession& ui) {
    AppState& app = ui.app;
    SimulationState* sim = ui.sim;
    RenderContext* render = ui.render;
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
                save_snapshot(&app, composer_render_scope_surface(&app, render, &ui.scope, 800, 480), "scope", "scope");
            }
            if (ImGui::MenuItem("Save FFT Snapshot (PNG)")) {
                save_snapshot(&app, composer_render_fft_surface(&app, render, sim, &ui.scope, 800, 480), "fft", "FFT");
            }
            if (ImGui::MenuItem("Save Legend Snapshot (PNG)")) {
                save_snapshot(&app, composer_render_legend_surface(render, 400, 300), "legend", "legend");
            }
        }
        ImGui::EndMenu();
    }
}

void draw_menu_bar(UiSession& ui) {
    AppState& app = ui.app;
    if (!ImGui::BeginMenuBar()) return;
    draw_file_menu(ui);
    draw_view_menu(ui);
    draw_layout_menu(ui);
    if (ImGui::BeginMenu("Materials")) {
        if (ImGui::MenuItem("Material Browser...")) {
            app.material_browser_open = true;
        }
        ImGui::EndMenu();
    }
    draw_analysis_menu(ui);
    if (ImGui::BeginMenu("Tools")) {
        ImGui::MenuItem("Print Composer...", nullptr, &app.show_print_composer);
        ImGui::EndMenu();
    }

    ImGui::EndMenuBar();
}
