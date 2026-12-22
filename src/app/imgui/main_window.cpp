#include "main_window.h"

#include "composer.h"
#include "help_overlay.h"
#include "input_keyboard.h"
#include "layout_theme.h"
#include "materials_panel.h"
#include "measurements.h"
#include "menu_bar.h"
#include "panels.h"
#include "scope_panel.h"
#include "simulation_session.h"
#include "sources_panel.h"
#include "viewport.h"

#include "imgui_internal.h"

#include <algorithm>
#include <cfloat>

static constexpr float kStatusBarHeight = 26.0f;

/* Full-window host for the dock space and the menu bar. */
static ImGuiID draw_dock_host(UiSession& ui) {
    ImGuiViewport* main_viewport = ImGui::GetMainViewport();
    ImVec2 host_pos = main_viewport->Pos;
    ImVec2 host_size = ImVec2(main_viewport->Size.x, main_viewport->Size.y - kStatusBarHeight);
    if (host_size.y < 0.0f) host_size.y = 0.0f;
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
    ui.dockspace_id = dockspace_id;

    if (!ui.layout_initialized && !ui.has_saved_layout) {
        ui.layout_dirty = true;
    }
    if (ui.layout_dirty) {
        apply_layout_preset(dockspace_id, ui.current_layout);
        ui.layout_dirty = false;
        ui.layout_initialized = true;
    }

    ImGui::DockSpace(dockspace_id, ImVec2(0.0f, 0.0f), ImGuiDockNodeFlags_None);

    draw_menu_bar(ui);

    ImGui::End();
    return dockspace_id;
}

/* The panel of the field. draw_viewport_overlay() fills it later in the frame, when the picture is ready. */
static void draw_viewport_window(UiSession& ui, ImGuiID dockspace_id) {
    AppState& app = ui.app;
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0.0f, 0.0f));
    ImGuiWindowFlags viewport_flags = ImGuiWindowFlags_NoScrollbar |
                                          ImGuiWindowFlags_NoScrollWithMouse |
                                          ImGuiWindowFlags_NoCollapse |
                                          ImGuiWindowFlags_NoBackground;
    ImGui::SetNextWindowDockID(dockspace_id, ui.viewport_to_middle ? ImGuiCond_Always : ImGuiCond_FirstUseEver);
    ui.viewport_to_middle = false;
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
}

static void draw_toolbar_window(UiSession& ui, ImGuiID dockspace_id) {
    AppState& app = ui.app;
    if (!app.show_toolbar_panel) return;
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
        const ImGuiWindow* probes = ImGui::FindWindowByName("Probes");
        bool probes_behind = app.show_probes_panel && probes && probes->DockIsActive && !probes->DockTabIsVisible;
        if (IconButton(ICON_SNAP, "Probes", app.show_probes_panel && !probes_behind)) {
            if (probes_behind) {
                ImGui::SetWindowFocus("Probes");  // brings its tab to the front
            } else {
                app.show_probes_panel = !app.show_probes_panel;
            }
        }
        if (IconButton(ICON_PAINT, "Paint mode", ui.paint_mode)) toggle_paint_mode(ui);
        if (IconButton(ICON_RESET_VIEW, "Reset View")) reset_all_views(ui);
        if (IconButton(ICON_LAYOUT, "Layout presets")) ImGui::OpenPopup("LayoutPresets");
        if (ImGui::BeginPopup("LayoutPresets")) {
            draw_layout_entries(ui);
            ImGui::EndPopup();
        }
        if (IconButton(ICON_COMPOSER, "Print Composer")) app.show_print_composer = true;
        if (IconButton(ICON_HELP, "Help", ui.show_help_overlay)) ui.show_help_overlay = !ui.show_help_overlay;
        ImGui::PopStyleVar(2);
    }
    ImGui::End();
}

static void bring_tabs_to_front(const std::vector<ImGuiID>& tabs) {
    for (ImGuiID tab : tabs) {
        for (ImGuiWindow* w : ImGui::GetCurrentContext()->Windows) {
            if (w->TabId == tab && w->WasActive) {
                ImGui::FocusWindow(w);
                break;
            }
        }
    }
    if (!tabs.empty()) ImGui::FocusWindow(nullptr);
}

static void draw_panel_windows(UiSession& ui) {
    AppState& app = ui.app;
    WizardState& wizard = ui.wizard;
    SimulationState* sim = ui.sim;
    RenderContext* render = ui.render;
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
            draw_run_controls_panel(ui);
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
            draw_scope_panel(ui);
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
}

static void draw_status_bar(UiSession& ui) {
    AppState& app = ui.app;
    SimulationState* sim = ui.sim;
    ImGuiViewport* main_viewport = ImGui::GetMainViewport();
    ImGui::SetNextWindowPos(ImVec2(main_viewport->Pos.x,
                                  main_viewport->Pos.y + main_viewport->Size.y - kStatusBarHeight));
    ImGui::SetNextWindowSize(ImVec2(main_viewport->Size.x, kStatusBarHeight));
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
}

void draw_main_window(UiSession& ui) {
    AppState& app = ui.app;
    std::vector<ImGuiID> tabs_to_front;
    if (!ui.layout_just_loaded) tabs_to_front.swap(ui.tabs_to_front);  // the panels have to open first
    ui.layout_just_loaded = false;
    bring_tabs_to_front(tabs_to_front);
    ImGuiID dockspace_id = draw_dock_host(ui);
    draw_viewport_window(ui, dockspace_id);
    draw_toolbar_window(ui, dockspace_id);
    compute_viewport_layout(&app, app.viewport_size);
    draw_panel_windows(ui);
    draw_annotation_popup(&app);
    handle_rebootstrap_request(ui);
    draw_status_bar(ui);
    draw_help_overlay(ui);
}
