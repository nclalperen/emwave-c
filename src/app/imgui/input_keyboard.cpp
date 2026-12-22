#include "input_keyboard.h"

#include "layout_theme.h"
#include "simulation_session.h"
#include "sources_panel.h"
#include "viewport.h"

#include "analysis.h"
#include "boundary.h"
#include "fdtd_core.h"
#include "sources.h"
#include "core/material_library.h"
#include "ui_render.h"

#include "imgui_internal.h"

#include <cmath>
#include <cstdio>

static void pan_viewport(UiSession& ui, ViewportInstance* vp, int scale, float dx, float dy) {
    if (!ui.app.viewport_valid || !ui.sim || !vp) return;
    vp->pan_x += dx;
    vp->pan_y += dy;
    clamp_pan_offset(vp, ui.sim, scale);
    sync_pan_from(&ui.app, *vp);
    show_pan_hud(&ui.app, *vp);
}

/* Zooms around the centre of the viewport. */
static void zoom_viewport(UiSession& ui, ViewportInstance* vp, int scale, float factor) {
    if (!ui.app.viewport_valid || !ui.sim || !vp) return;
    apply_zoom_at_point(vp, ui.render, ui.sim, &scale, vp->size.x * 0.5f, vp->size.y * 0.5f, factor, false);
    sync_zoom_from(&ui.app, *vp);
    ui.scale = scale;
    show_zoom_hud(&ui.app, vp->zoom);
}

void toggle_paint_mode(UiSession& ui) {
    ui.paint_mode = !ui.paint_mode;
    ui_log_add(&ui.app, "Paint mode: %s", ui.paint_mode ? "ON" : "OFF");
}

/* For the menu and the panels: the mouse crosses other viewports on its way there, so the active one
 * is not always the one the user looks at. */
void show_grid_in_all_views(AppState* app, bool show) {
    for (ViewportInstance& vp : app->viewports) vp.show_grid = show;
}

/* Every viewport back to the default zoom, without a pan. */
void reset_all_views(UiSession& ui) {
    AppState& app = ui.app;
    if (!app.viewport_valid || !ui.sim) return;
    int scale = (int)std::lround(kDefaultViewportZoom);
    for (int i = 0; i < 4; ++i) {
        if (!app.viewports[i].valid) continue;
        reset_view_transform(&app.viewports[i], ui.render, ui.sim, &scale, kDefaultViewportZoom);
    }
    ui.scale = scale;
    show_zoom_hud(&app, kDefaultViewportZoom);
    app.hud_pan_value = ImVec2(0.0f, 0.0f);
    app.hud_pan_timer = 1.0f;
}

static bool text_box_has_keyboard() {
    // io.WantTextInput says the same, but one frame late: too late for a key right after the click
    const ImGuiContext& g = *ImGui::GetCurrentContext();
    return g.ActiveId != 0 && g.ActiveId == g.InputTextState.ID;
}

/* Closes the popup on top: a menu with its submenus, a list, a box or a dialog. False if none is open. */
static bool close_top_popup() {
    const ImVector<ImGuiPopupData>& open = ImGui::GetCurrentContext()->OpenPopupStack;
    int level = open.Size - 1;
    if (level < 0) return false;
    // A submenu opens again at once under the mouse, so its menu has to go too
    while (level > 0 && open[level].Window && (open[level].Window->Flags & ImGuiWindowFlags_ChildMenu)) --level;
    ImGui::ClosePopupToLevel(level, true);
    return true;
}

/* Escape closes what is open, one thing at a time, then leaves the tool in use. It never quits. */
static void handle_escape(UiSession& ui) {
    AppState& app = ui.app;
    if (close_top_popup()) return;
    if (ui.show_help_overlay) {
        ui.show_help_overlay = false;
    } else if (app.placing_source) {
        app.placing_source = false;
        ui_log_add(&app, "Source tool: cancelled.");
    } else if (app.placing_block) {
        app.placing_block = false;
        app.block_first_set = false;
        ui_log_add(&app, "Block tool: cancelled.");
    } else if (app.composer_pick_region_active) {
        app.composer_pick_region_active = false;
        app.composer_pick_region_dragging = false;
        app.pick_region_active = false;
        ui_log_add(&app, "Region tool: cancelled.");
    } else if (app.area_mode) {
        app.area_mode = false;
        app.current_area.vertices.clear();
        app.current_area.closed = false;
        ui_log_add(&app, "Area tool: cancelled");
    } else if (app.ruler_mode) {
        app.ruler_mode = false;
        app.ruler_first_point_set = false;
        ui_log_add(&app, "Ruler tool: cancelled.");
    } else if (ui.paint_mode) {
        toggle_paint_mode(ui);
    }
}

/* Shortcuts that work regardless of ImGui focus; returns true when handled. */
static bool handle_global_shortcut(UiSession& ui, SDL_Keycode key) {
    AppState& app = ui.app;
    switch (key) {
        case SDLK_ESCAPE:
            handle_escape(ui);
            return true;
        case SDLK_q:
            ui.running = false;
            return true;

        case SDLK_F1:
            ui.show_help_overlay = !ui.show_help_overlay;
            return true;

        case SDLK_F2:
            ui.current_layout = LAYOUT_BEGINNER;
            ui.layout_dirty = true;
            ui_log_add(&app, "Layout: Beginner");
            return true;

        case SDLK_F3:
            ui.current_layout = LAYOUT_POWER_USER;
            ui.layout_dirty = true;
            ui_log_add(&app, "Layout: Power User");
            return true;

        case SDLK_F4:
            ui.current_layout = LAYOUT_ANALYSIS;
            ui.layout_dirty = true;
            ui_log_add(&app, "Layout: Analysis");
            return true;

        case SDLK_F7:
            ui.current_layout = LAYOUT_CANVAS_FIRST;
            ui.layout_dirty = true;
            ui_log_add(&app, "Layout: Canvas First");
            return true;

        case SDLK_1:
        case SDLK_KP_1:
            if (SDL_GetModState() & KMOD_ALT) {
                app.viewport_layout = VIEWPORT_SINGLE;
                ui_log_add(&app, "Layout: Single viewport");
                return true;
            }
            break;
        case SDLK_2:
        case SDLK_KP_2:
            if (SDL_GetModState() & KMOD_ALT) {
                app.viewport_layout = VIEWPORT_HORIZONTAL;
                ui_log_add(&app, "Layout: Horizontal split");
                return true;
            }
            break;
        case SDLK_3:
        case SDLK_KP_3:
            if (SDL_GetModState() & KMOD_ALT) {
                app.viewport_layout = VIEWPORT_VERTICAL;
                ui_log_add(&app, "Layout: Vertical split");
                return true;
            }
            break;
        case SDLK_4:
        case SDLK_KP_4:
            if (SDL_GetModState() & KMOD_ALT) {
                app.viewport_layout = VIEWPORT_QUAD;
                ui_log_add(&app, "Layout: Quad view");
                return true;
            }
            break;

        case SDLK_F5:
            load_preset(ui, "waveguide.json");
            return true;

        case SDLK_F6:
            load_preset(ui, "iris_filter.json");
            return true;

        default:
            break;
    }

    if ((SDL_GetModState() & KMOD_CTRL) && key == SDLK_s) {
        save_configuration(ui);
        return true;
    }
    return false;
}

/* Shortcuts that only work when ImGui does not want the keyboard. */
static void handle_context_shortcut(UiSession& ui, SDL_Keycode key) {
    AppState& app = ui.app;
    WizardState& wizard = ui.wizard;
    SimulationState* sim = ui.sim;
    RenderContext* render = ui.render;
    SDL_Keymod mod = SDL_GetModState();
    ViewportInstance* active_vp = ensure_active_viewport(&app);
    int active_scale = active_vp ? (int)std::lround(active_vp->zoom) : ui.scale;
    if (active_scale < 1) active_scale = 1;
    const float pan_step = (mod & KMOD_SHIFT) ? 50.0f : 10.0f;
    switch (key) {
        case SDLK_EQUALS:
        case SDLK_KP_PLUS:
            if (mod & KMOD_CTRL) {
                zoom_viewport(ui, active_vp, active_scale, 1.2f);
                break;
            }
            break;

        case SDLK_MINUS:
        case SDLK_KP_MINUS:
            if (mod & KMOD_CTRL) {
                zoom_viewport(ui, active_vp, active_scale, 0.8f);
                break;
            }
            break;

        case SDLK_LEFT:
            pan_viewport(ui, active_vp, active_scale, pan_step, 0.0f);
            break;
        case SDLK_RIGHT:
            pan_viewport(ui, active_vp, active_scale, -pan_step, 0.0f);
            break;
        case SDLK_UP:
            pan_viewport(ui, active_vp, active_scale, 0.0f, pan_step);
            break;
        case SDLK_DOWN:
            pan_viewport(ui, active_vp, active_scale, 0.0f, -pan_step);
            break;

        case SDLK_0:
        case SDLK_HOME:
            if ((mod & KMOD_CTRL) || key == SDLK_HOME) {
                reset_all_views(ui);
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
            toggle_paint_mode(ui);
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
            if (active_vp) {
                active_vp->show_grid = !active_vp->show_grid;
                ui_log_add(&app, "Grid overlay: %s", active_vp->show_grid ? "ON" : "OFF");
            }
            break;
        case SDLK_e: {
            // Field -> Material -> Overlay -> Field, as "Channel" in the Cfg box
            if (!active_vp) break;
            const char* name = "Field (Ez)";
            if (active_vp->viz_mode == VIEWPORT_VIZ_OVERLAY) {
                active_vp->viz_mode = VIEWPORT_VIZ_EZ;
            } else if (active_vp->viz_mode == VIEWPORT_VIZ_MATERIAL) {
                active_vp->viz_mode = VIEWPORT_VIZ_OVERLAY;
                name = "Overlay";
            } else {
                active_vp->viz_mode = VIEWPORT_VIZ_MATERIAL;
                name = "Material";
            }
            ui_log_add(&app, "View mode: %s", name);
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

void handle_key_down(UiSession& ui, const SDL_Event& e) {
    SDL_Keycode key = e.key.keysym.sym;
    if (text_box_has_keyboard()) return;
    if (key == SDLK_ESCAPE && e.key.repeat) return;  // held down, it would close one thing after the other
    if (handle_global_shortcut(ui, key)) return;
    if (!ImGui::GetIO().WantCaptureKeyboard) handle_context_shortcut(ui, key);
}
