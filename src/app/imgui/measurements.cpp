#include "measurements.h"

#include "viewport.h"

#include "imgui_internal.h"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdio>
#include <vector>

static double calculate_area_m2(const AreaMeasurement& a, const SimulationState* sim) {
    if (!sim || a.vertices.size() < 3) return 0.0;
    double sum = 0.0;
    for (size_t i = 0; i < a.vertices.size(); ++i) {
        size_t j = (i + 1) % a.vertices.size();
        sum += (double)a.vertices[i].x * (double)a.vertices[j].y;
        sum -= (double)a.vertices[j].x * (double)a.vertices[i].y;
    }
    double area_cells = std::abs(sum) * 0.5;
    double dx = sim->lx / (double)sim->nx;
    double dy = sim->ly / (double)sim->ny;
    return area_cells * dx * dy;
}

static double calculate_perimeter_m(const AreaMeasurement& a, const SimulationState* sim) {
    if (!sim || a.vertices.size() < 2) return 0.0;
    double per_cells = 0.0;
    for (size_t i = 0; i < a.vertices.size(); ++i) {
        size_t j = (i + 1) % a.vertices.size();
        double dx = (double)a.vertices[j].x - (double)a.vertices[i].x;
        double dy = (double)a.vertices[j].y - (double)a.vertices[i].y;
        per_cells += std::sqrt(dx * dx + dy * dy);
    }
    double dx_m = sim->lx / (double)sim->nx;
    double dy_m = sim->ly / (double)sim->ny;
    double avg_cell = 0.5 * (dx_m + dy_m);
    return per_cells * avg_cell;
}

void close_area_measurement(AppState* app, const SimulationState* sim) {
    if (!app || !sim) return;
    if (app->current_area.vertices.size() < 3) return;
    app->current_area.closed = true;
    app->current_area.area_m2 = calculate_area_m2(app->current_area, sim);
    app->current_area.perimeter_m = calculate_perimeter_m(app->current_area, sim);
    app->measurements.areas.push_back(app->current_area);
    ui_log_add(app, "Area: %.6f m^2 | Perimeter: %.4f m",
               app->current_area.area_m2,
               app->current_area.perimeter_m);
    app->current_area.vertices.clear();
    app->current_area.closed = false;
    app->area_mode = false;
}

static void export_measurements_csv(const AppState* app, const char* path) {
    if (!app || !path) return;
    FILE* f = fopen(path, "w");
    if (!f) return;
    fprintf(f, "Type,ID,Value,Unit,Data\n");
    for (size_t i = 0; i < app->measurements.distances.size(); ++i) {
        const auto& d = app->measurements.distances[i];
        fprintf(f, "Distance,%zu,%.6f,m,\"(%.1f,%.1f)-(%.1f,%.1f) @ %.1f deg\"\n",
                i + 1,
                d.distance_m,
                d.a.x, d.a.y,
                d.b.x, d.b.y,
                d.angle_deg);
    }
    for (size_t i = 0; i < app->measurements.areas.size(); ++i) {
        const auto& a = app->measurements.areas[i];
        fprintf(f, "Area,%zu,%.6f,m2,\"%zu vertices | Perimeter=%.4f m\"\n",
                i + 1,
                a.area_m2,
                a.vertices.size(),
                a.perimeter_m);
    }
    for (size_t i = 0; i < app->measurements.annotations.size(); ++i) {
        const auto& ann = app->measurements.annotations[i];
        fprintf(f, "Annotation,%zu,,,\"(%.1f,%.1f): %s\"\n",
                i + 1,
                ann.grid_pos.x,
                ann.grid_pos.y,
                ann.text);
    }
    fclose(f);
}

void draw_measurement_history_panel(AppState* app) {
    if (!app) return;
    if (!ImGui::Begin("Measurement History", &app->show_measurement_history)) {
        ImGui::End();
        return;
    }

    ImGui::Checkbox("Show Distances", &app->show_distance_measurements);
        ImGui::Checkbox("Show Areas", &app->show_area_measurements);
        ImGui::Checkbox("Show Annotations", &app->show_annotations);
        ImGui::Separator();

        if (ImGui::TreeNode("Distances")) {
        for (size_t i = 0; i < app->measurements.distances.size(); ++i) {
            auto& d = app->measurements.distances[i];
            ImGui::PushID((int)i);
            ImGui::Text("%zu: %.6f m @ %.1f deg", i + 1, d.distance_m, d.angle_deg);
            ImGui::SameLine();
            if (ImGui::SmallButton("Delete")) {
                app->measurements.distances.erase(app->measurements.distances.begin() + i);
                ImGui::PopID();
                break;
            }
            ImGui::PopID();
        }
        ImGui::TreePop();
    }

        if (ImGui::TreeNode("Areas")) {
            for (size_t i = 0; i < app->measurements.areas.size(); ++i) {
                auto& a = app->measurements.areas[i];
                ImGui::PushID((int)i);
                ImGui::Text("%zu: Area=%.6f m^2, Perimeter=%.4f m", i + 1, a.area_m2, a.perimeter_m);
            ImGui::SameLine();
            if (ImGui::SmallButton("Delete")) {
                app->measurements.areas.erase(app->measurements.areas.begin() + i);
                ImGui::PopID();
                break;
            }
            ImGui::PopID();
            }
            ImGui::TreePop();
        }
        if (app->measurements.areas.size() > 0) {
            if (ImGui::Button("Clear Areas")) {
                app->measurements.areas.clear();
                ui_log_add(app, "Areas cleared");
            }
        }

        if (ImGui::TreeNode("Annotations")) {
            for (size_t i = 0; i < app->measurements.annotations.size(); ++i) {
                auto& ann = app->measurements.annotations[i];
                ImGui::PushID((int)i);
            ImGui::Checkbox("Visible", &ann.visible);
            ImGui::SameLine();
            ImGui::Text("%zu: \"%s\"", i + 1, ann.text);
            ImGui::SameLine();
            if (ImGui::SmallButton("Delete")) {
                app->measurements.annotations.erase(app->measurements.annotations.begin() + i);
                ImGui::PopID();
                break;
            }
            ImGui::PopID();
        }
        ImGui::TreePop();
    }

    if (ImGui::Button("Export CSV", ImVec2(-1, 0))) {
        export_measurements_csv(app, "measurements.csv");
        ui_log_add(app, "Measurements exported: measurements.csv");
    }
    if (ImGui::Button("Clear All", ImVec2(-1, 0))) {
        app->measurements.distances.clear();
        app->measurements.areas.clear();
        app->measurements.annotations.clear();
        ui_log_add(app, "Measurements cleared");
    }

    ImGui::End();
}

void draw_annotation_popup(AppState* app) {
    if (app->annotation_mode) {
        ImGui::OpenPopup("AddAnnotation");
        app->temp_annotation.font_size = ImGui::GetFontSize();
        app->annotation_mode = false;
    }
    app->annotation_popup_open = ImGui::BeginPopup("AddAnnotation");
    if (app->annotation_popup_open) {
        ImGui::InputText("Text", app->temp_annotation.text, IM_ARRAYSIZE(app->temp_annotation.text));
        ImGui::ColorEdit3("Color", (float*)&app->temp_annotation.color);
        const float text_scale = std::max(1.0f, ImGui::GetFontSize() / 16.0f);  // 16 px is the text at 100%
        ImGui::SliderFloat("Size", &app->temp_annotation.font_size, 8.0f * text_scale, 28.0f * text_scale, "%.0f px");
        if (ImGui::Button("Add", ImVec2(120, 0))) {
            app->measurements.annotations.push_back(app->temp_annotation);
            ImGui::CloseCurrentPopup();
            app->annotation_mode = false;
            ui_log_add(app, "Annotation added");
        }
        ImGui::SameLine();
        if (ImGui::Button("Cancel", ImVec2(120, 0))) {
            ImGui::CloseCurrentPopup();
            app->annotation_mode = false;
        }
        ImGui::EndPopup();
    }
}

void draw_area_overlay(UiSession& ui, const ViewportInstance* active_vp, int active_scale, ImDrawList* dl) {
    AppState& app = ui.app;
    SimulationState* sim = ui.sim;
    ImGuiIO& io = ImGui::GetIO();
    ImVec2 offset = compute_viewport_offset(*active_vp, sim, active_scale);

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
            ImFont* font = ImGui::GetFont();
            ImVec2 ts = font->CalcTextSizeA(ann.font_size, FLT_MAX, 0.0f, ann.text);
            ImVec2 pad(6.0f, 4.0f);
            ImVec2 b0 = ImVec2(sp.x - pad.x, sp.y - pad.y);
            ImVec2 b1 = ImVec2(sp.x + ts.x + pad.x, sp.y + ts.y + pad.y);
            dl->AddRectFilled(b0, b1, IM_COL32(0, 0, 0, 200), 4.0f);
            dl->AddRect(b0, b1, ImColor(ann.color), 4.0f, 0, 2.0f);
            dl->AddText(font, ann.font_size, sp, ImColor(ann.color), ann.text);
        }
    }
}

void draw_ruler_overlay(UiSession& ui, const ViewportInstance* active_vp, int active_scale, ImDrawList* dl) {
    AppState& app = ui.app;
    SimulationState* sim = ui.sim;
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

    auto draw_distance = [&](const ImVec2& a_grid, const ImVec2& b_grid, double distance_m, double angle_deg) {
        ImVec2 a_px = grid_to_screen(a_grid);
        ImVec2 b_px = grid_to_screen(b_grid);
        dl->AddLine(a_px, b_px, IM_COL32(255, 220, 80, 255), 2.0f);
        char buf[64];
        std::snprintf(buf, sizeof(buf), "%.3f m @ %.1f deg", distance_m, angle_deg);
        ImVec2 mid = ImVec2((a_px.x + b_px.x) * 0.5f, (a_px.y + b_px.y) * 0.5f);
        ImVec2 ts = ImGui::CalcTextSize(buf);
        ImVec2 box_min = ImVec2(mid.x - ts.x * 0.5f - 6.0f, mid.y - ts.y * 0.5f - 4.0f);
        ImVec2 box_max = ImVec2(mid.x + ts.x * 0.5f + 6.0f, mid.y + ts.y * 0.5f + 4.0f);
        dl->AddRectFilled(box_min, box_max, IM_COL32(20, 20, 20, 200), 4.0f);
        dl->AddText(ImVec2(box_min.x + 6.0f, box_min.y + 4.0f), IM_COL32(255, 230, 140, 255), buf);
    };
    if (app.show_distance_measurements) {
        for (const auto& d : app.measurements.distances) draw_distance(d.a, d.b, d.distance_m, d.angle_deg);
    }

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
            double dx_m = ((double)b_grid.x - (double)a_grid.x) *
                          (sim->lx / (double)sim->nx);
            double dy_m = ((double)b_grid.y - (double)a_grid.y) *
                          (sim->ly / (double)sim->ny);
            double distance_m = std::sqrt(dx_m * dx_m + dy_m * dy_m);
            double angle_deg = std::atan2(dy_m, dx_m) * 180.0 / IM_PI;
            draw_distance(a_grid, b_grid, distance_m, angle_deg);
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
