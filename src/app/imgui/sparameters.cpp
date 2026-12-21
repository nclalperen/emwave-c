#include "sparameters.h"

#include "implot.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>

static void clear_sparameter_data(AppState* app) {
    if (!app) return;
    app->sparam_freq_hz.clear();
    app->sparam_freq_ghz.clear();
    app->sparam_s21_mag.clear();
    app->sparam_s21_db.clear();
    app->sparam_s11_mag.clear();
    app->sparam_s11_db.clear();
    app->sparam_vswr.clear();
    app->sparam_peak_db = 0.0;
    app->sparam_peak_freq_hz = 0.0;
    app->sparam_f_low_hz = 0.0;
    app->sparam_f_high_hz = 0.0;
    app->sparam_f_center_hz = 0.0;
    app->sparam_bandwidth_hz = 0.0;
    app->sparam_data_loaded = false;
}

static void analyze_sparameter_bandwidth(AppState* app) {
    if (!app || app->sparam_freq_hz.empty()) return;
    app->sparam_peak_db = -1e9;
    app->sparam_peak_freq_hz = 0.0;
    const size_t count = app->sparam_freq_hz.size();
    for (size_t i = 0; i < count; ++i) {
        if (app->sparam_s21_db[i] > app->sparam_peak_db) {
            app->sparam_peak_db = app->sparam_s21_db[i];
            app->sparam_peak_freq_hz = app->sparam_freq_hz[i];
        }
    }
    double threshold = app->sparam_peak_db - 3.0;
    app->sparam_f_low_hz = 0.0;
    app->sparam_f_high_hz = 0.0;
    for (size_t i = 0; i < count; ++i) {
        if (app->sparam_s21_db[i] >= threshold) {
            if (app->sparam_f_low_hz == 0.0) {
                app->sparam_f_low_hz = app->sparam_freq_hz[i];
            }
            app->sparam_f_high_hz = app->sparam_freq_hz[i];
        }
    }
    if (app->sparam_f_high_hz > app->sparam_f_low_hz && app->sparam_f_low_hz > 0.0) {
        app->sparam_f_center_hz = 0.5 * (app->sparam_f_high_hz + app->sparam_f_low_hz);
        app->sparam_bandwidth_hz = app->sparam_f_high_hz - app->sparam_f_low_hz;
    } else {
        app->sparam_f_center_hz = 0.0;
        app->sparam_bandwidth_hz = 0.0;
    }
}

static bool load_sparameter_csv(AppState* app, const char* path) {
    if (!app || !path) return false;
    std::ifstream file(path);
    if (!file.is_open()) {
        return false;
    }
    clear_sparameter_data(app);
    std::string line;
    while (std::getline(file, line)) {
        if (line.empty()) continue;
        if (line[0] == '#') continue;
        if (line.find("freq") != std::string::npos) continue;
        std::stringstream ss(line);
        std::string freq_str;
        std::string s21_str;
        if (!std::getline(ss, freq_str, ',')) continue;
        if (!std::getline(ss, s21_str, ',')) continue;
        double freq = std::strtod(freq_str.c_str(), nullptr);
        double s21 = std::strtod(s21_str.c_str(), nullptr);
        if (!std::isfinite(freq) || !std::isfinite(s21)) continue;
        if (freq <= 0.0) continue;
        if (s21 < 0.0) s21 = 0.0;
        app->sparam_freq_hz.push_back(freq);
        app->sparam_s21_mag.push_back(s21);
    }
    if (app->sparam_freq_hz.empty()) {
        app->sparam_data_loaded = false;
        return false;
    }
    const double eps = 1e-12;
    size_t count = app->sparam_freq_hz.size();
    app->sparam_freq_ghz.resize(count);
    app->sparam_s21_db.resize(count);
    app->sparam_vswr.resize(count);
    app->sparam_s11_mag.resize(count);
    app->sparam_s11_db.resize(count);
    for (size_t i = 0; i < count; ++i) {
        double mag = app->sparam_s21_mag[i];
        double mag_clamped = std::min(std::max(mag, 0.0), 0.999999);
        app->sparam_freq_ghz[i] = app->sparam_freq_hz[i] * 1e-9;
        double db = 20.0 * std::log10(mag + eps);
        app->sparam_s21_db[i] = db;
        double s11 = std::sqrt(std::max(0.0, 1.0 - (mag_clamped * mag_clamped)));
        app->sparam_s11_mag[i] = s11;
        app->sparam_s11_db[i] = 20.0 * std::log10(s11 + eps);
        double vswr = (1.0 + s11) / std::max(1e-6, 1.0 - s11);
        app->sparam_vswr[i] = vswr;
    }
    analyze_sparameter_bandwidth(app);
    app->sparam_data_loaded = true;
    std::strncpy(app->sparam_csv_path, path, sizeof(app->sparam_csv_path));
    app->sparam_csv_path[sizeof(app->sparam_csv_path) - 1] = '\0';
    if (app->smith_freq_index >= (int)count) {
        app->smith_freq_index = (int)count - 1;
        if (app->smith_freq_index < 0) app->smith_freq_index = 0;
    }
    return true;
}

static void draw_resistance_circle(double r_norm) {
    if (r_norm < 0.0) return;
    double cx = r_norm / (1.0 + r_norm);
    double cr = 1.0 / (1.0 + r_norm);
    ImPlotPoint center_px = ImPlot::PlotToPixels(cx, 0.0);
    ImPlotPoint edge_px = ImPlot::PlotToPixels(cx + cr, 0.0);
    float radius = (float)std::fabs(edge_px.x - center_px.x);
    ImDrawList* dl = ImPlot::GetPlotDrawList();
    dl->AddCircle(ImVec2((float)center_px.x, (float)center_px.y),
                  radius,
                  IM_COL32(150, 150, 150, 120),
                  96,
                  1.0f);
}

static bool solve_circle_unit_intersection(double cx,
                                           double cy,
                                           double r,
                                           ImPlotPoint* out_point) {
    double d = 0.5 * (cx * cx + cy * cy + 1.0 - r * r);
    double A = cx * cx + cy * cy;
    double B = -2.0 * d * cx;
    double C = d * d - cy * cy;
    double disc = B * B - 4.0 * A * C;
    if (disc <= 0.0) return false;
    double sqrt_disc = std::sqrt(disc);
    double x1 = (-B + sqrt_disc) / (2.0 * A);
    double x2 = (-B - sqrt_disc) / (2.0 * A);
    double chosen = (std::fabs(x1 - 1.0) > 1e-3) ? x1 : x2;
    double y = 0.0;
    if (std::fabs(cy) > 1e-6) {
        y = (d - cx * chosen) / cy;
    } else {
        double val = 1.0 - chosen * chosen;
        if (val < 0.0) val = 0.0;
        y = std::sqrt(val);
        if (cy < 0.0) y = -y;
    }
    if (out_point) {
        *out_point = ImPlotPoint(chosen, y);
    }
    return true;
}

static void draw_reactance_arc(double x_norm) {
    if (std::fabs(x_norm) < 1e-3) return;
    double cy = 1.0 / x_norm;
    double cx = 1.0;
    double radius = 1.0 / std::fabs(x_norm);
    ImPlotPoint other;
    if (!solve_circle_unit_intersection(cx, cy, radius, &other)) {
        return;
    }
    const double pi = 3.14159265358979323846;
    double theta_start = std::atan2(0.0 - cy, 1.0 - cx);
    double theta_end = std::atan2(other.y - cy, other.x - cx);
    if (x_norm > 0.0) {
        if (theta_end < theta_start) theta_end += 2.0 * pi;
    } else {
        if (theta_end > theta_start) theta_end -= 2.0 * pi;
    }
    const int segments = 96;
    ImDrawList* dl = ImPlot::GetPlotDrawList();
    ImVec2 prev;
    bool has_prev = false;
    for (int i = 0; i <= segments; ++i) {
        double t = (double)i / (double)segments;
        double theta = theta_start + t * (theta_end - theta_start);
        double gx = cx + radius * std::cos(theta);
        double gy = cy + radius * std::sin(theta);
        if (gx * gx + gy * gy > 1.0025) continue;
        ImPlotPoint px = ImPlot::PlotToPixels(gx, gy);
        ImVec2 pos((float)px.x, (float)px.y);
        if (has_prev) {
            dl->AddLine(prev, pos, IM_COL32(150, 150, 150, 120), 1.0f);
        }
        prev = pos;
        has_prev = true;
    }
}

static void draw_smith_grid(const AppState* app) {
    ImDrawList* dl = ImPlot::GetPlotDrawList();
    ImPlotPoint center = ImPlot::PlotToPixels(0.0, 0.0);
    ImPlotPoint edge = ImPlot::PlotToPixels(1.0, 0.0);
    float radius = (float)std::fabs(edge.x - center.x);
    dl->AddCircle(ImVec2((float)center.x, (float)center.y),
                  radius,
                  IM_COL32(200, 200, 200, 255),
                  128,
                  2.0f);
    const double r_values[] = {0.2, 0.5, 1.0, 2.0, 5.0};
    for (double r_norm : r_values) {
        draw_resistance_circle(r_norm);
    }
    const double x_values[] = {0.2, 0.5, 1.0, 2.0, 5.0, -0.2, -0.5, -1.0, -2.0, -5.0};
    for (double x_norm : x_values) {
        draw_reactance_arc(x_norm);
    }
    if (app->smith_show_vswr_circles) {
        const double vswr_values[] = {2.0, 3.0, 5.0};
        for (double vs : vswr_values) {
            double gamma = (vs - 1.0) / (vs + 1.0);
            float circle_radius = radius * (float)gamma;
            dl->AddCircle(ImVec2((float)center.x, (float)center.y),
                          circle_radius,
                          IM_COL32(255, 200, 0, 90),
                          96,
                          1.0f);
        }
    }
    dl->AddLine(ImPlot::PlotToPixels(-1.0, 0.0),
                ImPlot::PlotToPixels(1.0, 0.0),
                IM_COL32(255, 255, 255, 80),
                1.0f);
    dl->AddLine(ImPlot::PlotToPixels(0.0, -1.0),
                ImPlot::PlotToPixels(0.0, 1.0),
                IM_COL32(255, 255, 255, 80),
                1.0f);
}

static void plot_smith_reflection_data(AppState* app) {
    const int max_samples = 1024;
    static double gamma_r[max_samples];
    static double gamma_i[max_samples];
    int count = (int)app->sparam_s11_mag.size();
    if (count <= 0) return;
    if (count > max_samples) count = max_samples;
    for (int i = 0; i < count; ++i) {
        double mag = app->sparam_s11_mag[i];
        gamma_r[i] = mag;
        gamma_i[i] = 0.0;
    }
    ImPlot::PlotLine("S11", gamma_r, gamma_i, count);
    if (app->smith_freq_index >= 0 && app->smith_freq_index < count) {
        int idx = app->smith_freq_index;
        ImPlot::PushStyleColor(ImPlotCol_Line, ImVec4(1, 0, 0, 1));
        ImPlot::PlotScatter("Current", &gamma_r[idx], &gamma_i[idx], 1);
        ImPlot::PopStyleColor();
    }
}

void draw_smith_chart(AppState* app) {
    if (!app || !app->smith_chart_open) return;
    ImGui::SetNextWindowSize(ImVec2(620.0f, 680.0f), ImGuiCond_FirstUseEver);
    if (!ImGui::Begin("Smith Chart", &app->smith_chart_open)) {
        ImGui::End();
        return;
    }

    ImGui::Checkbox("Impedance", &app->smith_show_impedance);
    ImGui::SameLine();
    if (!app->smith_show_impedance) {
        ImGui::TextDisabled("(Admittance view)");
    }
    ImGui::Checkbox("VSWR Circles", &app->smith_show_vswr_circles);
    ImGui::SameLine();
    ImGui::SetNextItemWidth(120.0f);
    ImGui::InputDouble("Z0 (Ω)", &app->smith_z0, 1.0, 10.0, "%.1f");

    ImGui::Separator();

    if (ImPlot::BeginPlot("##SmithChart",
                          ImVec2(-1, -1),
                          ImPlotFlags_Equal | ImPlotFlags_NoLegend)) {
        ImPlot::SetupAxis(ImAxis_X1, nullptr, ImPlotAxisFlags_NoDecorations);
        ImPlot::SetupAxis(ImAxis_Y1, nullptr, ImPlotAxisFlags_NoDecorations);
        ImPlot::SetupAxisLimits(ImAxis_X1, -1.1, 1.1, ImGuiCond_Always);
        ImPlot::SetupAxisLimits(ImAxis_Y1, -1.1, 1.1, ImGuiCond_Always);
        draw_smith_grid(app);
        if (!app->sparam_s11_mag.empty()) {
            plot_smith_reflection_data(app);
        } else {
            ImPlot::EndPlot();
            ImGui::TextUnformatted("Load S-parameters to populate chart.");
            ImGui::End();
            return;
        }
        ImPlot::EndPlot();
    }

    int count = (int)app->sparam_freq_hz.size();
    if (count > 0) {
        if (app->smith_freq_index >= count) app->smith_freq_index = count - 1;
        if (app->smith_freq_index < 0) app->smith_freq_index = 0;
        ImGui::Separator();
        ImGui::TextUnformatted("Probe Frequency");
        if (ImGui::SliderInt("##smith_freq_idx", &app->smith_freq_index, 0, count - 1)) {
            /* slider moved */
        }
        int idx = app->smith_freq_index;
        double freq_ghz = app->sparam_freq_hz[idx] * 1e-9;
        double s11_db = app->sparam_s11_db[idx];
        double vswr = app->sparam_vswr[idx];
        ImGui::Text("Frequency: %.3f GHz", freq_ghz);
        ImGui::Text("S11: %.2f dB", s11_db);
        ImGui::Text("VSWR: %.2f", vswr);
    } else {
        ImGui::TextUnformatted("No S-parameter data available.");
    }

    ImGui::End();
}

void draw_sparameter_window(AppState* app) {
    if (!app || !app->sparam_window_open) return;

    ImGui::SetNextWindowSize(ImVec2(850.0f, 620.0f), ImGuiCond_FirstUseEver);
    if (!ImGui::Begin("S-Parameters", &app->sparam_window_open)) {
        ImGui::End();
        return;
    }

    ImGui::InputText("CSV Path", app->sparam_csv_path, sizeof(app->sparam_csv_path));
    ImGui::SameLine();
    if (ImGui::Button("Load CSV")) {
        if (load_sparameter_csv(app, app->sparam_csv_path)) {
            ui_log_add(app, "Loaded S-parameters: %s", app->sparam_csv_path);
        } else {
            ui_log_add(app, "Failed to load: %s", app->sparam_csv_path);
        }
    }
    ImGui::SameLine();
    if (ImGui::Button("Clear Data")) {
        clear_sparameter_data(app);
        ui_log_add(app, "Cleared S-parameter data");
    }

    if (!app->sparam_data_loaded || app->sparam_freq_hz.empty()) {
        ImGui::Separator();
        ImGui::TextUnformatted("No S-parameter data loaded.");
        ImGui::TextWrapped("Run CLI sweep to generate sweep_results.csv, then load it here.");
        ImGui::End();
        return;
    }

    const int count = (int)app->sparam_freq_hz.size();
    const double* freq_ghz = app->sparam_freq_ghz.data();
    const double* s21_db = app->sparam_s21_db.data();
    const double* s11_db = app->sparam_s11_db.data();
    const double* vswr = app->sparam_vswr.data();

    ImGui::Separator();
    if (ImPlot::BeginPlot("S21 - Transmission", ImVec2(-1, 260))) {
        ImPlot::SetupAxis(ImAxis_X1, "Frequency (GHz)");
        ImPlot::SetupAxis(ImAxis_Y1, "S21 (dB)");
        ImPlot::PlotLine("S21", freq_ghz, s21_db, count);

        double threshold = app->sparam_peak_db - 3.0;
        ImPlot::PushStyleColor(ImPlotCol_Line, ImVec4(1, 0, 0, 1));
        ImPlot::PlotInfLines("-3 dB", &threshold, 1, ImPlotInfLinesFlags_Horizontal);
        ImPlot::PopStyleColor();

        ImPlotRect limits = ImPlot::GetPlotLimits();
        if (app->sparam_f_low_hz > 0.0) {
            double low = app->sparam_f_low_hz * 1e-9;
            double xs[2] = {low, low};
            double ys[2] = {limits.Y.Min, limits.Y.Max};
            ImPlot::PushStyleColor(ImPlotCol_Line, ImVec4(0, 1, 0, 1));
            ImPlot::PlotLine("f_low", xs, ys, 2);
            ImPlot::PopStyleColor();
        }
        if (app->sparam_f_high_hz > app->sparam_f_low_hz) {
            double high = app->sparam_f_high_hz * 1e-9;
            double xs[2] = {high, high};
            double ys[2] = {limits.Y.Min, limits.Y.Max};
            ImPlot::PushStyleColor(ImPlotCol_Line, ImVec4(0, 1, 0, 1));
            ImPlot::PlotLine("f_high", xs, ys, 2);
            ImPlot::PopStyleColor();
        }

        ImPlot::EndPlot();
    }

    if (ImPlot::BeginPlot("S11 - Reflection", ImVec2(-1, 220))) {
        ImPlot::SetupAxis(ImAxis_X1, "Frequency (GHz)");
        ImPlot::SetupAxis(ImAxis_Y1, "S11 (dB)");
        ImPlot::PlotLine("S11", freq_ghz, s11_db, count);
        double match_line = -10.0;
        ImPlot::PushStyleColor(ImPlotCol_Line, ImVec4(1, 1, 0, 1));
        ImPlot::PlotInfLines("-10 dB", &match_line, 1, ImPlotInfLinesFlags_Horizontal);
        ImPlot::PopStyleColor();
        ImPlot::EndPlot();
    }

    if (ImPlot::BeginPlot("VSWR", ImVec2(-1, 160))) {
        ImPlot::SetupAxis(ImAxis_X1, "Frequency (GHz)");
        ImPlot::SetupAxis(ImAxis_Y1, "VSWR");
        ImPlot::SetupAxisLimits(ImAxis_Y1, 1.0, 5.0, ImGuiCond_Always);
        ImPlot::PlotLine("VSWR", freq_ghz, vswr, count);
        double vswr_limit = 2.0;
        ImPlot::PushStyleColor(ImPlotCol_Line, ImVec4(1, 0.5f, 0, 1));
        ImPlot::PlotInfLines("VSWR=2", &vswr_limit, 1, ImPlotInfLinesFlags_Horizontal);
        ImPlot::PopStyleColor();
        ImPlot::EndPlot();
    }

    ImGui::Separator();
    ImGui::TextUnformatted("Bandwidth Analysis");
    ImGui::Columns(2, "sparam_stats", false);
    ImGui::SetColumnWidth(0, 160.0f);

    ImGui::Text("Peak S21:"); ImGui::NextColumn();
    ImGui::Text("%.2f dB @ %.3f GHz", app->sparam_peak_db, app->sparam_peak_freq_hz * 1e-9);
    ImGui::NextColumn();

    ImGui::Text("Center Freq:"); ImGui::NextColumn();
    ImGui::Text("%.3f GHz", app->sparam_f_center_hz * 1e-9);
    ImGui::NextColumn();

    ImGui::Text("Bandwidth:"); ImGui::NextColumn();
    if (app->sparam_bandwidth_hz > 0.0 && app->sparam_f_center_hz > 0.0) {
        ImGui::Text("%.3f GHz (%.1f%%)",
                    app->sparam_bandwidth_hz * 1e-9,
                    (app->sparam_bandwidth_hz / app->sparam_f_center_hz) * 100.0);
    } else {
        ImGui::TextDisabled("N/A");
    }
    ImGui::NextColumn();

    ImGui::Text("f_low:"); ImGui::NextColumn();
    ImGui::Text("%.3f GHz", app->sparam_f_low_hz * 1e-9);
    ImGui::NextColumn();

    ImGui::Text("f_high:"); ImGui::NextColumn();
    ImGui::Text("%.3f GHz", app->sparam_f_high_hz * 1e-9);
    ImGui::Columns(1);

    ImGui::End();
}
