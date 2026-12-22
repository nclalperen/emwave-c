#include "sparameters.h"

#include "implot.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

static constexpr double kPi = 3.14159265358979323846;

static double magnitude_db(double mag) {
    return 20.0 * std::log10(mag + 1e-12);
}

static double vswr_from_reflection(double mag) {
    return (1.0 + mag) / std::max(1e-6, 1.0 - mag);
}

static void clear_sparameter_data(AppState* app) {
    if (!app) return;
    app->sparam_freq_hz.clear();
    app->sparam_freq_ghz.clear();
    app->sparam_s21_mag.clear();
    app->sparam_s21_db.clear();
    app->sparam_s11_mag.clear();
    app->sparam_s11_re.clear();
    app->sparam_s11_im.clear();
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

/* Finds the -3 dB band around the peak. An edge stays 0 when S21 is still within
   3 dB of the peak at that end of the data: the sweep did not reach it. */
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
    if (app->sparam_s21_db.front() >= threshold) app->sparam_f_low_hz = 0.0;
    if (app->sparam_s21_db.back() >= threshold) app->sparam_f_high_hz = 0.0;
    if (app->sparam_f_high_hz > app->sparam_f_low_hz && app->sparam_f_low_hz > 0.0) {
        app->sparam_f_center_hz = 0.5 * (app->sparam_f_high_hz + app->sparam_f_low_hz);
        app->sparam_bandwidth_hz = app->sparam_f_high_hz - app->sparam_f_low_hz;
    } else {
        app->sparam_f_center_hz = 0.0;
        app->sparam_bandwidth_hz = 0.0;
    }
}

static std::vector<std::string> split_csv_line(const std::string& line) {
    std::vector<std::string> fields;
    std::stringstream ss(line);
    std::string field;
    while (std::getline(ss, field, ',')) {
        size_t first = field.find_first_not_of(" \t\r");
        size_t last = field.find_last_not_of(" \t\r");
        fields.push_back(first == std::string::npos ? std::string()
                                                    : field.substr(first, last - first + 1));
    }
    return fields;
}

/* Where each quantity is in a row; -1 when the file does not have it. */
struct SweepColumns {
    int freq = 0;
    int s21_mag = 1;  // files without a header line hold frequency and |S21|
    int s11_mag = -1;
    int s11_re = -1;
    int s11_im = -1;
};

static SweepColumns find_sweep_columns(const std::vector<std::string>& names) {
    auto find = [&](const char* name) {
        auto it = std::find(names.begin(), names.end(), name);
        return it == names.end() ? -1 : (int)(it - names.begin());
    };
    SweepColumns c;
    c.freq = find("freq_Hz");
    c.s21_mag = find("s21_mag");
    c.s11_mag = find("s11_mag");
    c.s11_re = find("s11_re");
    c.s11_im = find("s11_im");
    return c;
}

/* Reads the CSV written by a sweep, taking only quantities the file contains.
   Rows without numbers (below the cutoff frequency) are left out. */
static bool load_sparameter_csv(AppState* app, const char* path) {
    if (!app || !path) return false;
    std::ifstream file(path);
    if (!file.is_open()) {
        return false;
    }
    clear_sparameter_data(app);
    SweepColumns col;
    std::string line;
    while (std::getline(file, line)) {
        // The header is a comment when the CSV was saved from standard output
        size_t start = line.find_first_not_of("# \t\r");
        if (start == std::string::npos) continue;
        if (line.compare(start, 7, "freq_Hz") == 0) {
            col = find_sweep_columns(split_csv_line(line.substr(start)));
            if (col.s21_mag < 0) return false;
            continue;
        }
        if (line[0] == '#') continue;

        const std::vector<std::string> fields = split_csv_line(line);
        auto value = [&](int column) {
            return column < (int)fields.size() ? std::strtod(fields[column].c_str(), nullptr) : NAN;
        };
        const bool has_s11 = col.s11_mag >= 0;
        const bool has_s11_phase = col.s11_re >= 0 && col.s11_im >= 0;
        const double freq = value(col.freq);
        const double s21 = value(col.s21_mag);
        const double s11 = has_s11 ? value(col.s11_mag) : 0.0;
        const double s11_re = has_s11_phase ? value(col.s11_re) : 0.0;
        const double s11_im = has_s11_phase ? value(col.s11_im) : 0.0;
        if (!std::isfinite(freq) || freq <= 0.0 || !std::isfinite(s21) || !std::isfinite(s11) ||
            !std::isfinite(s11_re) || !std::isfinite(s11_im)) {
            continue;
        }

        app->sparam_freq_hz.push_back(freq);
        app->sparam_freq_ghz.push_back(freq * 1e-9);
        app->sparam_s21_mag.push_back(std::max(s21, 0.0));
        app->sparam_s21_db.push_back(magnitude_db(std::max(s21, 0.0)));
        if (has_s11) {
            app->sparam_s11_mag.push_back(s11);
            app->sparam_s11_db.push_back(magnitude_db(s11));
            app->sparam_vswr.push_back(vswr_from_reflection(s11));
        }
        if (has_s11_phase) {
            app->sparam_s11_re.push_back(s11_re);
            app->sparam_s11_im.push_back(s11_im);
        }
    }
    if (app->sparam_freq_hz.empty()) return false;

    analyze_sparameter_bandwidth(app);
    app->sparam_data_loaded = true;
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
    double theta_start = std::atan2(0.0 - cy, 1.0 - cx);
    // The part inside the unit circle always spans less than half a turn
    double sweep = std::remainder(std::atan2(other.y - cy, other.x - cx) - theta_start, 2.0 * kPi);
    const int segments = 96;
    ImDrawList* dl = ImPlot::GetPlotDrawList();
    ImVec2 prev;
    bool has_prev = false;
    for (int i = 0; i <= segments; ++i) {
        double t = (double)i / (double)segments;
        double theta = theta_start + t * sweep;
        double gx = cx + radius * std::cos(theta);
        double gy = cy + radius * std::sin(theta);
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

static void plot_smith_reflection_data(const AppState* app) {
    const double* re = app->sparam_s11_re.data();
    const double* im = app->sparam_s11_im.data();
    ImPlot::PlotLine("S11", re, im, (int)app->sparam_s11_re.size());
    ImPlot::PushStyleColor(ImPlotCol_Line, ImVec4(1, 0, 0, 1));
    ImPlot::PlotScatter("Current", &re[app->smith_freq_index], &im[app->smith_freq_index], 1);
    ImPlot::PopStyleColor();
}

void draw_smith_chart(AppState* app) {
    if (!app || !app->smith_chart_open) return;
    ImGui::SetNextWindowSize(ImVec2(620.0f, 680.0f), ImGuiCond_FirstUseEver);
    if (!ImGui::Begin("Smith Chart", &app->smith_chart_open)) {
        ImGui::End();
        return;
    }

    if (app->sparam_s11_re.empty()) {
        if (app->sparam_data_loaded) {
            ImGui::TextUnformatted("S11 was not measured.");
            ImGui::TextWrapped("The loaded file has no s11_re and s11_im columns, "
                               "so there is nothing to draw on a Smith chart.");
        } else {
            ImGui::TextUnformatted("No S-parameter data loaded.");
            ImGui::TextWrapped("Load a sweep in Analysis > S-Parameters to see its S11 here.");
        }
        ImGui::End();
        return;
    }
    const int count = (int)app->sparam_s11_re.size();
    app->smith_freq_index = std::clamp(app->smith_freq_index, 0, count - 1);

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

    // Square, so the circles stay round, with room below for the slider and four lines of text
    const float readout_height = ImGui::GetStyle().ItemSpacing.y * 2.0f + ImGui::GetFrameHeightWithSpacing() +
                                 ImGui::GetTextLineHeightWithSpacing() * 4.0f;
    const ImVec2 avail = ImGui::GetContentRegionAvail();
    const float side = std::max(200.0f, std::min(avail.x, avail.y - readout_height));
    if (ImPlot::BeginPlot("##SmithChart",
                          ImVec2(side, side),
                          ImPlotFlags_Equal | ImPlotFlags_NoLegend)) {
        ImPlot::SetupAxis(ImAxis_X1, nullptr, ImPlotAxisFlags_NoDecorations);
        ImPlot::SetupAxis(ImAxis_Y1, nullptr, ImPlotAxisFlags_NoDecorations);
        ImPlot::SetupAxisLimits(ImAxis_X1, -1.1, 1.1, ImGuiCond_Always);
        ImPlot::SetupAxisLimits(ImAxis_Y1, -1.1, 1.1, ImGuiCond_Always);
        draw_smith_grid(app);
        plot_smith_reflection_data(app);
        ImPlot::EndPlot();
    }

    ImGui::Separator();
    ImGui::TextUnformatted("Probe Frequency");
    ImGui::SliderInt("##smith_freq_idx", &app->smith_freq_index, 0, count - 1);
    const int idx = app->smith_freq_index;
    const double re = app->sparam_s11_re[idx];
    const double im = app->sparam_s11_im[idx];
    const double mag = std::hypot(re, im);
    ImGui::Text("Frequency: %.3f GHz", app->sparam_freq_ghz[idx]);
    ImGui::Text("S11: %.2f dB, %.1f deg", magnitude_db(mag), std::atan2(im, re) * 180.0 / kPi);
    ImGui::Text("VSWR: %.2f", vswr_from_reflection(mag));

    ImGui::End();
}

static void band_edge_text(double freq_hz) {
    if (freq_hz > 0.0) {
        ImGui::Text("%.3f GHz", freq_hz * 1e-9);
    } else {
        ImGui::TextDisabled("not reached in this sweep");
    }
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
        ImGui::TextWrapped("Run a sweep with emwave_cli (--run-mode=sweep) to generate sweep_s21.csv, then load it here.");
        ImGui::End();
        return;
    }

    const int count = (int)app->sparam_freq_hz.size();
    const double* freq_ghz = app->sparam_freq_ghz.data();
    const double* s21_db = app->sparam_s21_db.data();
    const bool has_s11 = !app->sparam_s11_mag.empty();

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
        if (app->sparam_f_high_hz > 0.0) {
            double high = app->sparam_f_high_hz * 1e-9;
            double xs[2] = {high, high};
            double ys[2] = {limits.Y.Min, limits.Y.Max};
            ImPlot::PushStyleColor(ImPlotCol_Line, ImVec4(0, 1, 0, 1));
            ImPlot::PlotLine("f_high", xs, ys, 2);
            ImPlot::PopStyleColor();
        }

        ImPlot::EndPlot();
    }

    if (!has_s11) {
        ImGui::TextUnformatted("S11 and VSWR were not measured.");
        ImGui::TextWrapped("The loaded file has no s11 columns.");
    }

    if (has_s11 && ImPlot::BeginPlot("S11 - Reflection", ImVec2(-1, 220))) {
        ImPlot::SetupAxis(ImAxis_X1, "Frequency (GHz)");
        ImPlot::SetupAxis(ImAxis_Y1, "S11 (dB)");
        ImPlot::PlotLine("S11", freq_ghz, app->sparam_s11_db.data(), count);
        double match_line = -10.0;
        ImPlot::PushStyleColor(ImPlotCol_Line, ImVec4(1, 1, 0, 1));
        ImPlot::PlotInfLines("-10 dB", &match_line, 1, ImPlotInfLinesFlags_Horizontal);
        ImPlot::PopStyleColor();
        ImPlot::EndPlot();
    }

    if (has_s11 && ImPlot::BeginPlot("VSWR", ImVec2(-1, 160))) {
        ImPlot::SetupAxis(ImAxis_X1, "Frequency (GHz)");
        ImPlot::SetupAxis(ImAxis_Y1, "VSWR");
        ImPlot::SetupAxisLimits(ImAxis_Y1, 1.0, 5.0, ImGuiCond_Always);
        ImPlot::PlotLine("VSWR", freq_ghz, app->sparam_vswr.data(), count);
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
    if (app->sparam_f_center_hz > 0.0) {
        ImGui::Text("%.3f GHz", app->sparam_f_center_hz * 1e-9);
    } else {
        ImGui::TextDisabled("N/A");
    }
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
    band_edge_text(app->sparam_f_low_hz);
    ImGui::NextColumn();

    ImGui::Text("f_high:"); ImGui::NextColumn();
    band_edge_text(app->sparam_f_high_hz);
    ImGui::Columns(1);

    ImGui::End();
}
