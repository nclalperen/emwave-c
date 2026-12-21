#include "measurements.h"

#include <cmath>
#include <cstdio>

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
