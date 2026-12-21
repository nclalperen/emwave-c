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

static void save_viewport_snapshot(UiSession& ui) {
    AppState& app = ui.app;
    std::filesystem::path outp = make_snapshot_path("viewport");
    SDL_Surface* snap = capture_frame(ui.render->renderer,
                                      (int)app.viewport_size.x,
                                      (int)app.viewport_size.y,
                                      1.0f);
    if (!snap) return;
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

void draw_viewport_context_menu(UiSession& ui, ViewportInstance* active_vp, int active_scale) {
    AppState& app = ui.app;
    WizardState& wizard = ui.wizard;
    SimulationState* sim = ui.sim;
    RenderContext* render = ui.render;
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
            if (ImGui::MenuItem("Save viewport snapshot (PNG)")) save_viewport_snapshot(ui);
            ImGui::Separator();
        }
        if (ui.paused && ImGui::MenuItem("Save viewport snapshot (PNG)")) save_viewport_snapshot(ui);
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
