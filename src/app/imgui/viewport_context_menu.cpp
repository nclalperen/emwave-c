#include "viewport_context_menu.h"

#include "capture.h"
#include "materials_panel.h"
#include "measurements.h"
#include "sources_panel.h"
#include "viewport.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <string>
#include <system_error>

static bool s_snapshot_requested = false;

void take_requested_snapshot(UiSession& ui) {
    AppState& app = ui.app;
    // The menu is still drawn in the frame it is clicked in
    if (!s_snapshot_requested || app.context_menu_open) return;
    s_snapshot_requested = false;

    std::filesystem::path outp = make_snapshot_path("viewport");
    std::string file = outp.string();
    std::string folder = outp.parent_path().string();
    SDL_Rect area = {(int)app.viewport_pos.x,
                     (int)app.viewport_pos.y,
                     (int)app.viewport_size.x,
                     (int)app.viewport_size.y};
    SDL_Surface* snap = capture_frame(ui.render->renderer, area);
    std::error_code ec;
    if (snap && save_surface_png(outp, snap)) {
        std::snprintf(app.composer_status, sizeof(app.composer_status), "Saved viewport snapshot: %s", file.c_str());
        ui_log_add(&app, "Saved viewport snapshot: %s", file.c_str());
        std::snprintf(app.composer_last_export_path, sizeof(app.composer_last_export_path), "%s", folder.c_str());
    } else if (!std::filesystem::is_directory(folder, ec)) {
        ui_log_add(&app, "Viewport snapshot failed: can't make the folder \"%s\"", folder.c_str());
    } else {
        ui_log_add(&app, "Viewport snapshot failed: %s", file.c_str());
    }
    SDL_FreeSurface(snap);
}

void draw_viewport_context_menu(UiSession& ui, ViewportInstance* active_vp, int active_scale) {
    AppState& app = ui.app;
    WizardState& wizard = ui.wizard;
    SimulationState* sim = ui.sim;
    RenderContext* render = ui.render;
    // A right-click elsewhere first closes the menu that is open; it opens again at the new place after that
    if (app.show_context_menu && !app.context_menu_open) {
        ImGui::OpenPopup("ViewportContextMenu");
        ImGui::SetNextWindowPos(app.context_menu_pos, ImGuiCond_Always);
        app.show_context_menu = false; // consume request
    }
    app.context_menu_open = ImGui::BeginPopup("ViewportContextMenu");
    if (app.context_menu_open) {
        int cx = app.context_menu_cell_i;
        int cy = app.context_menu_cell_j;
        ImGui::Text("Cell (%d, %d)", cx, cy);
        ImGui::Separator();
        if (ui.paused && app.viewport_valid) {
            if (ImGui::MenuItem("Save viewport snapshot (PNG)")) s_snapshot_requested = true;
            ImGui::Separator();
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
                // The field is drawn at whole steps only: take the largest that shows all of it
                float fit_zoom = std::max(1.0f, std::floor(std::min(fit_scale_x, fit_scale_y)));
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
        ImGui::EndPopup();
    }
}
