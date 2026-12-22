#include "panels.h"

#include "fdtd_core.h"
#include "input_keyboard.h"
#include "sources.h"
#include "viewport.h"
#include "core/material_library.h"
#include "imgui_internal.h"

#include <cstdio>

/* Scene overview panel ---------------------------------------------------- */
void draw_scene_panel(const SimulationState* sim, const WizardState& wizard) {
    ImGui::SetNextItemOpen(true, ImGuiCond_Once);
    if (!ImGui::CollapsingHeader("Scene")) return;

    ImGui::Indent();
    if (sim) {
        ImGui::Text("Grid: %d x %d", sim->nx, sim->ny);
        ImGui::Text("Domain: %.3f m x %.3f m", sim->lx, sim->ly);
        ImGui::Text("dt: %.3e s", sim->dt);
        ImGui::Separator();
    } else {
        ImGui::TextUnformatted("Simulation not available");
        ImGui::Unindent();
        return;
    }

    ImGui::Separator();
    ImGui::TextUnformatted("Materials");
    ImGui::Indent();
    ImGui::Text("Rectangles: %d", wizard.cfg.material_rect_count);
    ImGui::Unindent();

    ImGui::Separator();
    ImGui::TextUnformatted("Sources");
    ImGui::Indent();
    ImGui::Text("Count: %d (max %d)", wizard.cfg.source_count, MAX_SRC);
    ImGui::Unindent();
}

void draw_grid_panel(WizardState* wizard, AppState* app) {
    if (!wizard) return;
    ImGui::SetNextItemOpen(true, ImGuiCond_Once);
    if (!ImGui::CollapsingHeader("Grid & Domain")) return;

    ImGui::Indent();
    int nx = wizard->cfg.nx;
    if (ImGui::InputInt("Cells X (nx)", &nx)) {
        if (nx < 8) nx = 8;
        wizard->cfg.nx = nx;
    }
    int ny = wizard->cfg.ny;
    if (ImGui::InputInt("Cells Y (ny)", &ny)) {
        if (ny < 8) ny = 8;
        wizard->cfg.ny = ny;
    }

    double lx = wizard->cfg.lx;
    if (ImGui::InputDouble("Width (meters)", &lx, 0.01, 0.1, "%.3f")) {
        if (lx < 1e-3) lx = 1e-3;
        wizard->cfg.lx = lx;
    }
    double ly = wizard->cfg.ly;
    if (ImGui::InputDouble("Height (meters)", &ly, 0.01, 0.1, "%.3f")) {
        if (ly < 1e-3) ly = 1e-3;
        wizard->cfg.ly = ly;
    }

    float cfl = (float)wizard->cfg.cfl_safety;
    if (ImGui::SliderFloat("CFL Safety", &cfl, 0.1f, 0.99f, "%.2f")) {
        wizard->cfg.cfl_safety = (double)cfl;
    }

    const char* boundary_items[] = {"CPML", "Mur"};
    int boundary_idx = (wizard->cfg.boundary_mode == SIM_BOUNDARY_MUR) ? 1 : 0;
    if (ImGui::Combo("Boundary", &boundary_idx, boundary_items, IM_ARRAYSIZE(boundary_items))) {
        wizard->cfg.boundary_mode = (boundary_idx == 1) ? SIM_BOUNDARY_MUR : SIM_BOUNDARY_CPML;
    }

    ImGui::Separator();
    if (ImGui::Button("Apply Grid Changes & Restart")) {
        if (app) {
            app->request_rebootstrap = true;
            std::snprintf(app->rebootstrap_message,
                          sizeof(app->rebootstrap_message),
                          "Rebooted after grid/domain update");
        }
    }
    ImGui::Unindent();
}

void draw_run_settings_panel(WizardState* wizard, AppState* app) {
    if (!wizard) return;
    ImGui::SetNextItemOpen(true, ImGuiCond_Once);
    if (!ImGui::CollapsingHeader("Run Settings")) return;

    ImGui::Indent();
    const char* run_modes[] = {"Fixed steps", "Sweep"};
    int run_mode_idx = (wizard->cfg.run_mode == SIM_RUN_MODE_SWEEP) ? 1 : 0;
    if (ImGui::Combo("Run Mode", &run_mode_idx, run_modes, IM_ARRAYSIZE(run_modes))) {
        wizard->cfg.run_mode = (run_mode_idx == 1) ? SIM_RUN_MODE_SWEEP : SIM_RUN_MODE_FIXED_STEPS;
    }

    if (wizard->cfg.run_mode == SIM_RUN_MODE_FIXED_STEPS) {
        ImGui::InputInt("Run steps", &wizard->cfg.run_steps);
        if (wizard->cfg.run_steps < 1) wizard->cfg.run_steps = 1;
    } else {
        ImGui::InputInt("Sweep points", &wizard->cfg.sweep_points);
        if (wizard->cfg.sweep_points < 1) wizard->cfg.sweep_points = 1;
        ImGui::InputDouble("Sweep start (Hz)", &wizard->cfg.sweep_start_hz, 1e6, 1e8, "%.3e");
        if (wizard->cfg.sweep_start_hz < 1.0) wizard->cfg.sweep_start_hz = 1.0;
        ImGui::InputDouble("Sweep stop (Hz)", &wizard->cfg.sweep_stop_hz, 1e6, 1e8, "%.3e");
        if (wizard->cfg.sweep_stop_hz < wizard->cfg.sweep_start_hz) {
            wizard->cfg.sweep_stop_hz = wizard->cfg.sweep_start_hz;
        }
        ImGui::InputInt("Step limit (sweep)", &wizard->cfg.sweep_steps_per_point);
        if (wizard->cfg.sweep_steps_per_point < 1) wizard->cfg.sweep_steps_per_point = 1;
    }

    if (wizard->advanced) {
        ImGui::Separator();
        bool profile = wizard->cfg.enable_profile != 0;
        if (ImGui::Checkbox("Enable profiling", &profile)) {
            wizard->cfg.enable_profile = profile ? 1 : 0;
        }
        bool probe_log = wizard->cfg.enable_probe_log != 0;
        if (ImGui::Checkbox("Enable probe log", &probe_log)) {
            wizard->cfg.enable_probe_log = probe_log ? 1 : 0;
        }
        ImGui::InputText("Probe log path",
                         wizard->cfg.probe_log_path,
                         SIM_PROBE_LOG_PATH_MAX);
    } else {
        ImGui::Separator();
        ImGui::TextDisabled("Switch to Advanced mode for profiling/logging options.");
    }

    ImGui::Separator();
    if (ImGui::Button("Apply Run Settings & Restart")) {
        if (app) {
            app->request_rebootstrap = true;
            std::snprintf(app->rebootstrap_message,
                          sizeof(app->rebootstrap_message),
                          "Rebooted after run settings update");
        }
    }
    ImGui::Unindent();
}

/* Probes panel ------------------------------------------------------------ */
void draw_probes_panel(const SimulationState* sim) {
    ImGui::SetNextItemOpen(true, ImGuiCond_Once);
    if (!ImGui::CollapsingHeader("Probes")) return;

    ImGui::Indent();
#if EMWAVE_ENABLE_PORTS
    if (!sim) {
        ImGui::Unindent();
        return;
    }
    ImGui::Text("Ports enabled: %s", sim->ports_on ? "yes" : "no");
    ImGui::Separator();
    for (int p = 0; p < MAX_PORTS; ++p) {
        const Port& port = sim->ports[p];
        if (!port.active) continue;
        ImGui::Text("Port %d: x=%d, y0=%d, y1=%d, n=%d", p, port.x, port.y0, port.y1, port.n);
    }
#else
    ImGui::TextUnformatted("Ports are disabled in this build.");
#endif
    ImGui::Unindent();
}

/* Log panel --------------------------------------------------------------- */
void draw_log_panel(AppState* app) {
    if (!ImGui::Begin("Log")) {
        ImGui::End();
        return;
    }
    if (!app) {
        ImGui::End();
        return;
    }
    for (int i = 0; i < app->log_count; ++i) {
        ImGui::TextUnformatted(app->log_lines[i]);
    }
    ImGui::End();
}

void draw_run_controls_panel(UiSession& ui) {
    AppState& app = ui.app;
    SimulationState* sim = ui.sim;
    ImGui::SetNextItemOpen(true, ImGuiCond_Once);
    if (!ImGui::CollapsingHeader("Simulation Controls")) return;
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
    static const char* const scale_names[VIEWPORT_VIZ_S_MAG + 1] = {"Ez", "|Ez|", "Hx", "Hy", "|H|", "Sx", "Sy", "|S|"};
    const ViewportInstance* shown = ensure_active_viewport(&app);
    if (shown && viz_has_scale(shown->viz_mode)) {
        const ViewportViz view = viz_scale_view(shown->viz_mode);
        ImGui::Text("Field vmax (%s): %.3e", scale_names[view], ui.color_scales[view].vmax);
    } else {
        ImGui::TextUnformatted("Field vmax: -");
    }
    ImGui::Text("Scope vmax: %.3e", ui.scope_vmax);
    ImGui::Unindent();

    ImGui::Separator();
    ImGui::Checkbox("Basic mode", &app.basic_mode);

    ImGui::Separator();
    const ViewportInstance* active_vp = ensure_active_viewport(&app);
    bool grid = active_vp && active_vp->show_grid;
    if (ImGui::Button(grid ? "Hide grid###grid" : "Show grid###grid")) show_grid_in_all_views(&app, !grid);
}
