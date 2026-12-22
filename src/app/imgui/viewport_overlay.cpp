#include "viewport_overlay.h"

#include "block_outline_colors.h"
#include "composer.h"
#include "materials_panel.h"
#include "measurements.h"
#include "viewport.h"
#include "viewport_context_menu.h"

#include "core/material_library.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

static ImU32 to_imgui_color(SDL_Color c) {
    return IM_COL32(c.r, c.g, c.b, c.a);
}

/* A frame inside a..b. Filled strips on whole pixels, because AddRect softens the line and its colour. */
static void draw_inner_frame(ImDrawList* dl, ImVec2 a, ImVec2 b, float width, ImU32 col) {
    dl->AddRectFilled(a, ImVec2(b.x, a.y + width), col);
    dl->AddRectFilled(ImVec2(a.x, b.y - width), b, col);
    dl->AddRectFilled(a, ImVec2(a.x + width, b.y), col);
    dl->AddRectFilled(ImVec2(b.x - width, a.y), b, col);
}

/* A dark line inside the coloured one keeps the outline visible on pale metal and on the brightest wave.
   A thin block gets a single coloured pixel, so that its field still shows. Metal has no field to show. */
static void draw_block_outline(ImDrawList* dl, ImVec2 a, ImVec2 b, bool metal, ImU32 col, ImU32 edge_col) {
    const float short_side = std::min(b.x - a.x, b.y - a.y);
    const bool thin = short_side < 32.0f;
    const float line = thin ? 1.0f : 2.0f;
    if (!thin || (metal && short_side >= 5.0f)) draw_inner_frame(dl, a, b, line + 1.0f, edge_col);
    draw_inner_frame(dl, a, b, line, col);
}

/* Region selection for the Print Composer. */
static void handle_region_pick(UiSession& ui, const ViewportInstance& vp, int vp_idx, ImVec2 p0, ImVec2 viewport_offset, int vp_scale) {
    AppState& app = ui.app;
    SimulationState* sim = ui.sim;
    ImGuiIO& io = ImGui::GetIO();
    ImDrawList* overlay_dl = ImGui::GetWindowDrawList();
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
}

static void draw_scene_markers(UiSession& ui, ImVec2 p0, ImVec2 viewport_offset, int vp_scale) {
    AppState& app = ui.app;
    WizardState& wizard = ui.wizard;
    SimulationState* sim = ui.sim;
    ImDrawList* overlay_dl = ImGui::GetWindowDrawList();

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

    const ImU32 block_col = to_imgui_color(ui_render_block_outline_color());
    const ImU32 block_sel_col = to_imgui_color(BLOCK_OUTLINE_SELECTED);
    const ImU32 block_mat_col = to_imgui_color(BLOCK_OUTLINE_MATERIAL_SELECTED);
    const ImU32 block_edge_col = IM_COL32(0, 0, 0, 255);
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
        ImVec2 b0(std::round(x0), std::round(y0));
        /* A block smaller than a pixel still gets one. */
        ImVec2 b1(std::max(std::round(x1), b0.x + 1.0f), std::max(std::round(y1), b0.y + 1.0f));
        bool mat_match = overlay_sel_mat && rect_matches_material(r, overlay_sel_mat);
        ImU32 bcol = block_col;
        if (i == app.selected_block) {
            bcol = block_sel_col;
        } else if (mat_match) {
            bcol = block_mat_col;
        }
        draw_block_outline(overlay_dl, b0, b1, r.tag == 1, bcol, block_edge_col);
        char blabel[16];
        std::snprintf(blabel, sizeof(blabel), "B%d", i);
        overlay_dl->AddText(ImVec2(b0.x + 5.0f, b0.y + 5.0f), block_edge_col, blabel);
        overlay_dl->AddText(ImVec2(b0.x + 4.0f, b0.y + 4.0f), bcol, blabel);
    }
}

/* Previews under the cursor for the block, source and paint tools. */
static void draw_tool_previews(UiSession& ui, const ViewportInstance& vp, int vp_idx, ImVec2 p0, ImVec2 viewport_offset, int vp_scale) {
    AppState& app = ui.app;
    SimulationState* sim = ui.sim;
    ImGuiIO& io = ImGui::GetIO();
    ImDrawList* overlay_dl = ImGui::GetWindowDrawList();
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

/* Frames, labels and markers of all panes; returns the hovered pane or -1. */
static int draw_viewport_panes(UiSession& ui) {
    AppState& app = ui.app;
    SimulationState* sim = ui.sim;
    ImDrawList* overlay_dl = ImGui::GetWindowDrawList();
    ImVec2 win_origin = ImGui::GetWindowPos();
    const char* labels[] = {"A", "B", "C", "D"};
    const char* viz_labels[] = {"Ez", "|Ez|", "Hx", "Hy", "|H|", "Sx", "Sy", "|S|", "Ex", "Ey", "Hz", "Material", "Overlay"};
    int hovered_idx = -1;
    ImVec2 mp = ImGui::GetIO().MousePos;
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
            handle_region_pick(ui, vp, vp_idx, p0, viewport_offset, vp_scale);
            draw_scene_markers(ui, p0, viewport_offset, vp_scale);
            draw_tool_previews(ui, vp, vp_idx, p0, viewport_offset, vp_scale);
        }
        overlay_dl->PopClipRect();
    }
    return hovered_idx;
}

static void toggle_button(const char* label, bool* value, const ImVec4& on_col) {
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
}

static void draw_view_config_popup(AppState& app, ViewportInstance* active_vp) {
    app.view_config_popup_open = ImGui::BeginPopup("ViewportCfgPopup");
    if (app.view_config_popup_open) {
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
        ImGui::EndPopup();
    }
}

static void draw_zoom_buttons(UiSession& ui, ViewportInstance* active_vp, int& active_scale) {
    AppState& app = ui.app;
    SimulationState* sim = ui.sim;
    RenderContext* render = ui.render;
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
}

/* Grid, axis, centre, cursor cell and channel controls. */
static void draw_view_controls(UiSession& ui, ViewportInstance* active_vp, int& active_scale) {
    AppState& app = ui.app;
    SimulationState* sim = ui.sim;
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

static void draw_viewport_toolbar(UiSession& ui, ViewportInstance* active_vp, int& active_scale) {
    AppState& app = ui.app;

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
        draw_view_config_popup(app, active_vp);
    }
    draw_zoom_buttons(ui, active_vp, active_scale);

    ImGui::Spacing();
    ImGui::Separator();
    ImGui::Spacing();

    draw_view_controls(ui, active_vp, active_scale);
    ImGui::EndChild();
    ImGui::PopStyleVar(2);
    ImGui::PopStyleColor();
}

static void draw_hud_badges(const AppState& app, const ViewportInstance* active_vp, ImDrawList* dl) {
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
}

/* Crosshair, origin marker and labelled rulers. */
static void draw_axes(UiSession& ui, const ViewportInstance* active_vp, int active_scale, ImDrawList* dl) {
    AppState& app = ui.app;
    SimulationState* sim = ui.sim;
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

        // Label only as many major ticks as fit next to each other
        const int major_step = 5 * grid_step;
        auto label_step = [&](float label_extent) {
            const float major_px = (float)(major_step * active_scale);
            int step = 1;
            for (int next : {2, 5, 10, 20, 50}) {
                if ((float)step * major_px >= label_extent) break;
                step = next;
            }
            return step * major_step;
        };
        const ImVec2 widest_label = ImGui::CalcTextSize("000.0 cm");
        const int label_step_x = label_step(widest_label.x + 12.0f);
        const int label_step_y = label_step(widest_label.y + 6.0f);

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
            bool major = (cx % major_step) == 0;
            float tick = major ? tick_long : tick_short;
            dl->AddLine(ImVec2(x, vp_origin.y),
                        ImVec2(x, vp_origin.y + tick),
                        IM_COL32(180, 180, 190, 190),
                        1.0f);
            if (cx % label_step_x == 0 && cell_w_m > 0.0) {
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
            bool major = (cy % major_step) == 0;
            float tick = major ? tick_long : tick_short;
            dl->AddLine(ImVec2(vp_origin.x, y),
                        ImVec2(vp_origin.x + tick, y),
                        IM_COL32(180, 180, 190, 190),
                        1.0f);
            if (cy % label_step_y == 0 && cell_h_m > 0.0) {
                char buf[32];
                format_dist(cell_h_m * (double)cy, buf, sizeof(buf));
                ImVec2 ts = ImGui::CalcTextSize(buf);
                ImVec2 pos = ImVec2(vp_origin.x + tick + pad,
                                    y - ts.y * 0.5f);
                dl->AddText(pos, IM_COL32(210, 210, 220, 200), buf);
            }
        }
    }
}

void draw_viewport_overlay(UiSession& ui) {
    AppState& app = ui.app;
    SimulationState* sim = ui.sim;
    app.toolbar_valid = false;
    // Hidden while any popup is open, except those about the field itself. The Cfg box and the
    // right-click menu are drawn in here, so ImGui would close them if this were skipped.
    const bool field_popup_open = app.annotation_popup_open || app.view_config_popup_open ||
                                  app.context_menu_open;
    const bool block_overlay_for_popup = ImGui::IsPopupOpen("New Source", ImGuiPopupFlags_AnyPopupId) &&
                                         !field_popup_open;
    if (!app.viewport_valid || !ui.viewport_texture || block_overlay_for_popup) return;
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

        int hovered_idx = draw_viewport_panes(ui);
        if (                    hovered_idx >= 0 &&
            ImGui::IsWindowHovered(ImGuiHoveredFlags_ChildWindows)) {
            app.active_viewport_idx = hovered_idx;
            active_vp = ensure_active_viewport(&app);
            active_scale = active_vp ? (int)std::lround(active_vp->zoom) : active_scale;
            if (active_scale < 1) active_scale = 1;
        }
        draw_viewport_toolbar(ui, active_vp, active_scale);
    }

    ViewportInstance* active_vp = ensure_active_viewport(&app);
    int active_scale = active_vp ? (int)std::lround(active_vp->zoom) : 1;
    if (active_scale < 1) active_scale = 1;

    ImDrawList* dl = ImGui::GetWindowDrawList();
    draw_hud_badges(app, active_vp, dl);
    draw_axes(ui, active_vp, active_scale, dl);
    if (sim && app.viewport_valid && active_vp) {
        draw_area_overlay(ui, active_vp, active_scale, dl);
        draw_ruler_overlay(ui, active_vp, active_scale, dl);
    }
    draw_viewport_context_menu(ui, active_vp, active_scale);
    ImGui::End();
}
