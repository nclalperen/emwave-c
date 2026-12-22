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
#include <fstream>
#include <map>
#include <string>
#include <vector>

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

static const char* const kLayoutFile = "custom_layout.ini";
static const char* const kPanelSection = "[emwave][Panels]";

struct PanelSwitch {
    const char* window;
    bool* open;
};

static std::vector<PanelSwitch> panel_switches(AppState& app) {
    return {{kToolbarWindowName, &app.show_toolbar_panel},
            {"Grid & Domain", &app.show_grid_panel},
            {"Scenes", &app.show_scene_panel},
            {"Sources", &app.show_sources_panel},
            {"Materials / Blocks", &app.show_blocks_panel},
            {"Material Legend", &app.show_material_legend},
            {"Run Controls", &app.show_run_panel},
            {"Run Settings", &app.show_run_settings_panel},
            {"Probes", &app.show_probes_panel},
            {"Scope", &app.show_scope_window},
            {"Log", &app.show_log_panel},
            {"Material Browser", &app.material_browser_open},
            {"S-Parameters", &app.sparam_window_open},
            {"Smith Chart", &app.smith_chart_open},
            {"Measurement History", &app.show_measurement_history}};
}

/* The settings of Dear ImGui, then which panels are open: Dear ImGui does not know that. */
static void save_layout(UiSession& ui) {
    std::ofstream out(kLayoutFile);
    out << ImGui::SaveIniSettingsToMemory() << kPanelSection << "\n";
    for (const PanelSwitch& p : panel_switches(ui.app)) out << p.window << "=" << (*p.open ? 1 : 0) << "\n";
    out.close();
    ui_log_add(&ui.app, out ? "Layout saved: %s" : "Layout not saved, cannot write %s", kLayoutFile);
}

struct SavedLayout {
    std::string ini;                   // for Dear ImGui
    std::vector<ImGuiID> tabs_in_front;
    std::map<std::string, bool> open;  // by window; empty in a file from before the panels were saved
};

/* Dear ImGui takes a damaged file as it is and then lays the panels over each other, or crashes over a
 * panel in a dock node that is not there. So the tree of dock nodes has to be whole. */
static bool read_layout(std::istream& in, ImGuiID dockspace_id, SavedLayout* out) {
    struct Node {
        ImGuiID root;
        int children;
        bool split;
    };
    struct Dock {
        size_t line;
        std::string window;
        ImGuiID node;
    };
    std::map<ImGuiID, Node> nodes;
    std::vector<Dock> docks;
    std::vector<std::string> lines;
    std::string section, window;
    int central_nodes = 0;
    bool has_panels = false;

    for (std::string line; std::getline(in, line);) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        for (unsigned char c : line) {
            if (c < 32 && c != '\t') return false;
        }
        lines.push_back(line);
        if (line.empty() || line[0] == ';') continue;
        if (line[0] == '[') {
            size_t split = line.find("][");
            if (split == std::string::npos || line.back() != ']') return false;
            section = line.substr(0, split + 1);
            window = line.substr(split + 2, line.size() - split - 3);
            has_panels = has_panels || line == kPanelSection;
            continue;
        }
        const char* text = line.c_str();
        unsigned id = 0, parent = 0, id_of_tab = 0;
        int x = 0, y = 0, n = 0;
        if (section == "[Window]") {
            if (std::strncmp(text, "DockId=", 7) == 0) {
                if (std::sscanf(text, "DockId=0x%8X", &id) != 1) return false;
                docks.push_back({lines.size() - 1, window, id});
            } else if ((std::strncmp(text, "Pos=", 4) == 0 && std::sscanf(text, "Pos=%d,%d", &x, &y) != 2) ||
                       (std::strncmp(text, "Size=", 5) == 0 && std::sscanf(text, "Size=%d,%d", &x, &y) != 2) ||
                       line.find('=') == std::string::npos) {
                return false;
            }
        } else if (section == "[Docking]") {
            char kind[10] = "";
            if (std::sscanf(text, " %9s ID=0x%8X%n", kind, &id, &n) != 2 || id == 0 || nodes.count(id)) return false;
            bool is_space = std::strcmp(kind, "DockSpace") == 0;
            if (!is_space && std::strcmp(kind, "DockNode") != 0) return false;
            const char* rest = text + n;
            ImGuiID root = id;
            if (std::sscanf(rest, " Parent=0x%8X SizeRef=%d,%d", &parent, &x, &y) == 3) {
                auto p = nodes.find(parent);
                if (p == nodes.end()) return false;
                ++p->second.children;
                root = p->second.root;
            } else {
                const char* pos = std::strstr(rest, " Pos=");
                int w = 0, h = 0;
                if (!pos || std::sscanf(pos, " Pos=%d,%d Size=%d,%d", &x, &y, &w, &h) != 4) return false;
            }
            if (root == dockspace_id && std::strstr(rest, " CentralNode=1")) ++central_nodes;
            const char* tab = std::strstr(rest, " Selected=0x");
            if (tab && std::sscanf(tab, " Selected=0x%8X", &id_of_tab) == 1) out->tabs_in_front.push_back(id_of_tab);
            nodes[id] = {root, 0, std::strstr(rest, " Split=") != nullptr};
        } else if (section == "[emwave]") {
            size_t eq = line.rfind('=');
            if (eq == std::string::npos || (line.substr(eq) != "=0" && line.substr(eq) != "=1")) return false;
            out->open[line.substr(0, eq)] = line.back() == '1';
        } else if (section.empty()) {
            return false;
        }
    }
    if (!nodes.count(dockspace_id) || central_nodes != 1) return false;
    for (const auto& n : nodes) {
        if (n.second.children != (n.second.split ? 2 : 0)) return false;
    }
    for (const Dock& d : docks) {
        // Older files name an outdated node for the Viewport, which goes to the middle then
        bool outdated = !has_panels && d.window == "Viewport";
        auto node = nodes.find(d.node);
        if (!outdated && node != nodes.end() && !node->second.split) continue;
        if (has_panels && (d.window == "Viewport" || out->open[d.window])) return false;
        lines[d.line].clear();  // a closed panel can name a node that is gone
    }
    for (const std::string& line : lines) out->ini += line + "\n";
    return true;
}

void load_layout(UiSession& ui) {
    std::ifstream in(kLayoutFile);
    if (!in) {
        ui_log_add(&ui.app, "No saved layout: %s", kLayoutFile);
        return;
    }
    SavedLayout saved;
    if (!read_layout(in, ui.dockspace_id, &saved)) {
        ui_log_add(&ui.app, "Layout not loaded, the file is damaged: %s", kLayoutFile);
        return;
    }
    for (const PanelSwitch& p : panel_switches(ui.app)) {
        auto it = saved.open.find(p.window);
        if (it == saved.open.end()) continue;
        if (it->second && !*p.open) ui.tabs_to_front = saved.tabs_in_front;  // a panel that opens jumps to the front
        *p.open = it->second;
    }
    ui.viewport_to_middle = saved.open.empty();
    ui.layout_just_loaded = true;
    ImGui::LoadIniSettingsFromMemory(saved.ini.c_str(), saved.ini.size());
    ui_log_add(&ui.app, "Layout loaded: %s", kLayoutFile);
}

void draw_layout_entries(UiSession& ui) {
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
        save_layout(ui);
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
