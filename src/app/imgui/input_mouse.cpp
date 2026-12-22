#include "input_mouse.h"

#include "composer.h"
#include "input_keyboard.h"
#include "materials_panel.h"
#include "measurements.h"
#include "sources_panel.h"
#include "viewport.h"

#include "imgui_internal.h"
#include "imgui_impl_sdl2.h"

#include <algorithm>
#include <cmath>

static void end_panning(UiSession& ui) {
    AppState& app = ui.app;
    app.viewport_panning = false;
    ui.shift_right_panning = false;
    ui.panning_viewport_idx = -1;
}

static bool field_menu_open(const AppState& app) {
    return app.view_config_popup_open || app.context_menu_open;
}

/* The mouse is on the Cfg box, one of its lists or the right-click menu, not on the field below. */
static bool over_field_menu(const AppState& app) {
    const ImGuiWindow* hovered = ImGui::GetCurrentContext()->HoveredWindow;
    return field_menu_open(app) && hovered && (hovered->RootWindow->Flags & ImGuiWindowFlags_Popup);
}

/* The field itself is under this point: no other window or menu lies over it, no dialog blocks it. */
static bool field_is_on_top_at(int x, int y) {
    if (ImGui::GetTopMostPopupModal()) return false;
    ImGuiWindow* top = nullptr;
    ImGui::FindHoveredWindowEx(ImVec2((float)x, (float)y), false, &top, nullptr);
    if (!top) return false;
    // The panel itself lies above its overlay when it floats, and alone while a top menu is open
    return top->RootWindow == ImGui::FindWindowByName("ViewportOverlayWindow") ||
           top->RootWindow == ImGui::FindWindowByName("Viewport");
}

static void handle_mouse_wheel(UiSession& ui, const SDL_Event& e) {
    AppState& app = ui.app;
    if (over_field_menu(app)) return;
    SimulationState* sim = ui.sim;
    RenderContext* render = ui.render;
    // Zoom with wheel on the hovered viewport (per-viewport).
    int mx, my;
    SDL_GetMouseState(&mx, &my);
    int hit = (app.viewport_valid && sim) ? get_viewport_at_mouse(app, mx, my) : -1;
    if (hit >= 0 && !over_viewport_toolbar(app, mx, my)) {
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
    }
}

static void handle_middle_down(UiSession& ui, const SDL_Event& e) {
    AppState& app = ui.app;
    SimulationState* sim = ui.sim;
    ImGuiIO& io = ImGui::GetIO();
    if (!app.viewport_valid || !sim || io.WantCaptureMouse) {
        return;
    }
    int mx = e.button.x;
    int my = e.button.y;
    if (over_viewport_toolbar(app, e.button.x, e.button.y)) return;
    int hit = get_viewport_at_mouse(app, mx, my);
    if (hit < 0) return;
    app.active_viewport_idx = hit;
    ViewportInstance* vp = ensure_active_viewport(&app);
    if (!vp) return;
    float local_x = (float)mx - (app.viewport_pos.x + vp->pos.x);
    float local_y = (float)my - (app.viewport_pos.y + vp->pos.y);
    if (local_x >= 0.0f && local_y >= 0.0f &&
        local_x < vp->size.x && local_y < vp->size.y) {
        app.viewport_panning = true;
        ui.panning_viewport_idx = app.active_viewport_idx;
        app.pan_start_mouse = ImVec2((float)mx, (float)my);
        app.pan_start_offset = ImVec2(vp->pan_x, vp->pan_y);
    }
}

static void handle_right_down(UiSession& ui, const SDL_Event& e) {
    AppState& app = ui.app;
    SimulationState* sim = ui.sim;
    SDL_Keymod btn_mod = SDL_GetModState();
    if (!app.viewport_valid || !sim || !field_is_on_top_at(e.button.x, e.button.y)) {
        return;
    }
    if (over_viewport_toolbar(app, e.button.x, e.button.y)) return;  // Let ImGui handle toolbar interactions
    if (btn_mod & KMOD_SHIFT) {
        int mx = e.button.x;
        int my = e.button.y;
        int hit = get_viewport_at_mouse(app, mx, my);
        if (hit >= 0) app.active_viewport_idx = hit;
        ViewportInstance* vp = ensure_active_viewport(&app);
        if (!vp) return;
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
        if (!vp) return;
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
                    return;
                }
                app.show_context_menu = true;
                app.context_menu_pos = ImVec2((float)mx, (float)my);
                app.context_menu_cell_i = ix;
                app.context_menu_cell_j = iy;
            }
        }
    }
}

static void handle_left_down(UiSession& ui, const SDL_Event& e) {
    AppState& app = ui.app;
    WizardState& wizard = ui.wizard;
    SimulationState* sim = ui.sim;
    ui.left_press_in_field = false;
    // With a menu open the click chooses in it or closes it; it must not also change the field
    if (!app.viewport_valid || field_menu_open(app)) {
        return;
    }
    if (SDL_GetModState() & KMOD_ALT) {
        int mx = e.button.x;
        int my = e.button.y;
        int hit = get_viewport_at_mouse(app, mx, my);
        if (hit < 0) return;
        app.active_viewport_idx = hit;
        ViewportInstance* vp = ensure_active_viewport(&app);
        if (!vp) return;
        float local_x = (float)mx - (app.viewport_pos.x + vp->pos.x);
        float local_y = (float)my - (app.viewport_pos.y + vp->pos.y);
        if (local_x >= 0.0f && local_y >= 0.0f &&
            local_x < vp->size.x && local_y < vp->size.y) {
            app.viewport_panning = true;
            ui.panning_viewport_idx = app.active_viewport_idx;
            app.pan_start_mouse = ImVec2((float)mx, (float)my);
            app.pan_start_offset = ImVec2(vp->pan_x, vp->pan_y);
            return;
        }
    }

    int mx = e.button.x;
    int my = e.button.y;
    if (over_viewport_toolbar(app, e.button.x, e.button.y)) return;  // Ignore clicks on the viewport toolbar
    int hit = get_viewport_at_mouse(app, mx, my);
    if (hit < 0) return;
    ui.left_press_in_field = true;
    app.active_viewport_idx = hit;
    ViewportInstance* vp = ensure_active_viewport(&app);
    if (!vp) return;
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
            return;
        }
        if (app.area_mode) {
            app.current_area.vertices.push_back(ImVec2((float)ix, (float)iy));
            return;
        }
        if (app.placing_block) {
            if (!app.block_first_set) {
                app.block_first_set = true;
                app.block_first_i = ix;
                app.block_first_j = iy;
            }
            return;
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
            return;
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
            return;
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
            return;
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
            return;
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
                return;  // Don't process other click actions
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
}

static void handle_mouse_motion(UiSession& ui, const SDL_Event& e) {
    AppState& app = ui.app;
    WizardState& wizard = ui.wizard;
    SimulationState* sim = ui.sim;
    if (app.viewport_panning) {
        if (!app.viewport_valid || !sim) {
            return;
        }
        ViewportInstance* vp = nullptr;
        if (ui.panning_viewport_idx >= 0 &&
            ui.panning_viewport_idx < 4 &&
            app.viewports[ui.panning_viewport_idx].valid) {
            vp = &app.viewports[ui.panning_viewport_idx];
        } else {
            vp = ensure_active_viewport(&app);
        }
        if (!vp) return;
        int scale_local = (int)std::lround(vp->zoom);
        if (scale_local < 1) scale_local = 1;
        float delta_x = (float)e.motion.x - app.pan_start_mouse.x;
        float delta_y = (float)e.motion.y - app.pan_start_mouse.y;
        vp->pan_x = app.pan_start_offset.x + delta_x;
        vp->pan_y = app.pan_start_offset.y + delta_y;
        clamp_pan_offset(vp, sim, scale_local);
        sync_pan_from(&app, *vp);
        show_pan_hud(&app, *vp);
        return;
    }
    // Handle source dragging first
    if (ui.dragging_source &&
        ui.dragged_source_idx >= 0 &&
        ui.dragged_source_idx < MAX_SRC) {
        if (!app.viewport_valid) {
            return;
        }

        int mx = e.motion.x;
        int my = e.motion.y;
        int hit = get_viewport_at_mouse(app, mx, my);
        if (hit >= 0) app.active_viewport_idx = hit;
        ViewportInstance* vp = ensure_active_viewport(&app);
        if (!vp) return;
        int scale_local = (int)std::lround(vp->zoom);
        if (scale_local < 1) scale_local = 1;
        float local_x = (float)mx - (app.viewport_pos.x + vp->pos.x);
        float local_y = (float)my - (app.viewport_pos.y + vp->pos.y);

        if (local_x < 0.0f || local_y < 0.0f ||
            local_x >= vp->size.x || local_y >= vp->size.y) {
            return;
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
    // Then handle paint drag, but only for a press that began in the field: one that chose in a
    // menu or closed it must not paint when the mouse moves before the button is let go
    else if (ui.paint_mode && ui.left_press_in_field && !field_menu_open(app) &&
             (e.motion.state & SDL_BUTTON_LMASK)) {
        if (!app.viewport_valid) {
            return;
        }
        int mx = e.motion.x;
        int my = e.motion.y;
        int hit = get_viewport_at_mouse(app, mx, my);
        if (hit >= 0) app.active_viewport_idx = hit;
        ViewportInstance* vp = ensure_active_viewport(&app);
        if (!vp) return;
        int scale_local = (int)std::lround(vp->zoom);
        if (scale_local < 1) scale_local = 1;
        float local_x = (float)mx - (app.viewport_pos.x + vp->pos.x);
        float local_y = (float)my - (app.viewport_pos.y + vp->pos.y);
        if (local_x < 0.0f || local_y < 0.0f) {
            return;
        }
        if (local_x >= vp->size.x || local_y >= vp->size.y) {
            return;
        }
        ImVec2 viewport_offset = compute_viewport_offset(*vp, sim, scale_local);
        float field_x = local_x - viewport_offset.x;
        float field_y = local_y - viewport_offset.y;
        int ix = (int)(field_x / (float)scale_local);
        int iy = (int)(field_y / (float)scale_local);
        if (ix < 0 || iy < 0 || ix >= sim->nx || iy >= sim->ny) {
            return;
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
}

static void handle_left_up(UiSession& ui, const SDL_Event& e) {
    AppState& app = ui.app;
    SimulationState* sim = ui.sim;
    if (app.viewport_panning) {
        end_panning(ui);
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

static void handle_window_event(UiSession& ui, const SDL_Event& e) {
    AppState& app = ui.app;
    RenderContext* render = ui.render;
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
}

static void handle_mouse_button(UiSession& ui, const SDL_Event& e) {
    const bool down = (e.type == SDL_MOUSEBUTTONDOWN);
    switch (e.button.button) {
        case SDL_BUTTON_MIDDLE:
            if (down) handle_middle_down(ui, e);
            else if (ui.app.viewport_panning) end_panning(ui);
            break;
        case SDL_BUTTON_RIGHT:
            if (down) handle_right_down(ui, e);
            else if (ui.shift_right_panning || ui.app.viewport_panning) end_panning(ui);
            break;
        case SDL_BUTTON_LEFT:
            if (down) handle_left_down(ui, e);
            else handle_left_up(ui, e);
            break;
        default:
            break;
    }
}

void process_events(UiSession& ui) {
    SDL_Event e;
    while (SDL_PollEvent(&e)) {
        ImGui_ImplSDL2_ProcessEvent(&e);
        switch (e.type) {
            case SDL_QUIT:
                ui.running = false;
                break;
            case SDL_WINDOWEVENT:
                handle_window_event(ui, e);
                break;
            case SDL_KEYDOWN:
                handle_key_down(ui, e);
                break;
            case SDL_MOUSEWHEEL:
                handle_mouse_wheel(ui, e);
                break;
            case SDL_MOUSEBUTTONDOWN:
            case SDL_MOUSEBUTTONUP:
                handle_mouse_button(ui, e);
                break;
            case SDL_MOUSEMOTION:
                handle_mouse_motion(ui, e);
                break;
            default:
                break;
        }
    }
}
