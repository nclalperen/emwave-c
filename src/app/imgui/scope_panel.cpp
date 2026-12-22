#include "scope_panel.h"

#include "implot.h"

#include <cmath>
#include <cstdio>
#include <vector>

int compute_scope_fft(const Scope* scope,
                      double dt,
                      double* freq,
                      double* mag,
                      double* phase,
                      int max_fft) {
    if (!scope || !scope->y || scope->n <= 8 || dt <= 0.0) return 0;
    if (!freq || !mag || !phase || max_fft <= 0) return 0;

    int Nfft = scope->n;
    if (Nfft > max_fft) Nfft = max_fft;
    if (Nfft < 64) return 0;

    std::vector<double> x(Nfft);
    int start = (scope->head - Nfft + scope->n) % scope->n;
    for (int k = 0; k < Nfft; ++k) {
        int idx = (start + k) % scope->n;
        x[k] = scope->y[idx];
    }

    double mean = 0.0;
    for (int k = 0; k < Nfft; ++k) mean += x[k];
    mean /= (double)Nfft;

    const double two_pi = 2.0 * 3.14159265358979323846;
    if (Nfft > 1) {
        for (int k = 0; k < Nfft; ++k) {
            double w = 0.5 * (1.0 - std::cos(two_pi * (double)k / (double)(Nfft - 1)));
            x[k] = (x[k] - mean) * w;
        }
    } else {
        for (int k = 0; k < Nfft; ++k) {
            x[k] = (x[k] - mean);
        }
    }

    int half = Nfft / 2;
    if (half <= 1) return 0;

    for (int k = 0; k < half; ++k) {
        double real = 0.0;
        double imag = 0.0;
        for (int n = 0; n < Nfft; ++n) {
            double angle = -two_pi * (double)k * (double)n / (double)Nfft;
            double c = std::cos(angle);
            double s = std::sin(angle);
            real += x[n] * c;
            imag += x[n] * s;
        }
        real /= (double)Nfft;
        imag /= (double)Nfft;
        mag[k] = std::sqrt(real * real + imag * imag);
        phase[k] = std::atan2(imag, real) * (180.0 / 3.14159265358979323846);
        freq[k] = (double)k / ((double)Nfft * dt);
    }

    return half;
}

static void draw_scope_tab(UiSession& ui) {
    if (ui.scope.y && ui.scope.n > 0) {
        const int N = ui.scope.n;
        static float values[1024];
        int max_samples = (N <= (int)(sizeof(values) / sizeof(values[0]))) ? N : (int)(sizeof(values) / sizeof(values[0]));
        double vmin = 0.0, vmax_scope = 0.0;
        bool first = true;
        for (int i = 0; i < max_samples; ++i) {
            int idx = (ui.scope.head + i) % N;
            double v = ui.scope.y[idx];
            values[i] = (float)v;
            if (first) {
                vmin = vmax_scope = v;
                first = false;
            } else {
                if (v < vmin) vmin = v;
                if (v > vmax_scope) vmax_scope = v;
            }
        }

        float ymin = 0.0f;
        float ymax = 0.0f;
        if (ui.scope_vmax > 0.0) {
            ymax = (float)ui.scope_vmax;
            ymin = -ymax;
        } else {
            ymin = (float)vmin;
            ymax = (float)vmax_scope;
            if (ymin == ymax) {
                ymin -= 1.0f;
                ymax += 1.0f;
            }
        }

        ImVec2 plot_size = ImGui::GetContentRegionAvail();
        if (plot_size.y < 120.0f) plot_size.y = 120.0f;
        ImGui::PlotLines("Probe Ez(center)", values, max_samples, 0, nullptr, ymin, ymax, plot_size);
    } else {
        ImGui::TextUnformatted("Scope: no data available");
    }
}

static void draw_fft_tab(UiSession& ui) {
    AppState& app = ui.app;
    SimulationState* sim = ui.sim;
    if (ui.scope.n > 0 && sim) {
        static bool use_db_scale = true;
        ImGui::Checkbox("dB Scale", &use_db_scale);
        static double fft_freq[1024];
        static double fft_mag[1024];
        static double fft_mag_db[1024];
        static double fft_phase[1024];
        int fft_points =
            compute_scope_fft(&ui.scope, sim->dt, fft_freq, fft_mag, fft_phase,
                              IM_ARRAYSIZE(fft_freq));
        if (fft_points > 1) {
            int plot_count = fft_points - 1;
            const double eps = 1e-12;
            if (use_db_scale) {
                for (int i = 0; i < fft_points; ++i) {
                    fft_mag_db[i] = 20.0 * std::log10(fft_mag[i] + eps);
                }
            }
            const double* mag_view = use_db_scale ? fft_mag_db : fft_mag;
            const char* mag_label = use_db_scale ? "FFT (dB)" : "FFT";
            const double* freq_view = fft_freq + 1;
            const double* mag_plot = mag_view + 1;
            const double* phase_plot = fft_phase + 1;
            if (plot_count > 0 &&
                ImPlot::BeginPlot("FFT Magnitude", ImVec2(-1, 240))) {
                ImPlot::SetupAxis(ImAxis_X1, "Frequency (Hz)");
                ImPlot::SetupAxis(ImAxis_Y1,
                                  use_db_scale ? "Magnitude (dB)"
                                               : "Magnitude");
                ImPlot::SetupAxisScale(ImAxis_X1, ImPlotScale_Log10);
                ImPlot::PlotLine(mag_label, freq_view, mag_plot, plot_count);

                int peak_idx = 1;
                double peak_val = mag_view[1];
                for (int i = 2; i < fft_points; ++i) {
                    if (mag_view[i] > peak_val) {
                        peak_val = mag_view[i];
                        peak_idx = i;
                    }
                }
                double peak_freq = fft_freq[peak_idx];
                ImPlot::Annotation(peak_freq,
                                   peak_val,
                                   ImVec4(1, 1, 0, 1),
                                   ImVec2(10, -10),
                                   true,
                                   "Peak: %.2f GHz",
                                   peak_freq * 1e-9);

                double sim_freq_marker = sim->freq;
                ImPlot::DragLineX(1, &sim_freq_marker, ImVec4(1, 0, 0, 1), 1.0f, ImPlotDragToolFlags_NoInputs);

                ImPlot::EndPlot();
            }

            if (plot_count > 0 &&
                ImPlot::BeginPlot("FFT Phase", ImVec2(-1, 180))) {
                ImPlot::SetupAxis(ImAxis_X1, "Frequency (Hz)");
                ImPlot::SetupAxis(ImAxis_Y1, "Phase (deg)");
                ImPlot::SetupAxisScale(ImAxis_X1, ImPlotScale_Log10);
                ImPlot::PlotLine("Phase", freq_view, phase_plot, plot_count);
                ImPlot::EndPlot();
            }

            if (ImGui::Button("Export FFT to CSV")) {
                FILE* fp = fopen("fft_export.csv", "w");
                if (fp) {
                    fprintf(fp, "# FFT Export\n");
                    fprintf(fp, "# Center frequency: %.12e Hz\n", sim->freq);
                    fprintf(fp,
                            "Frequency(Hz),Magnitude,Magnitude(dB),Phase(deg)\n");
                    for (int i = 0; i < fft_points; ++i) {
                        double mag_db = 20.0 * std::log10(fft_mag[i] + eps);
                        fprintf(fp,
                                "%.12e,%.12e,%.12e,%.12e\n",
                                fft_freq[i],
                                fft_mag[i],
                                mag_db,
                                fft_phase[i]);
                    }
                    fclose(fp);
                    ui_log_add(&app, "FFT exported: fft_export.csv");
                } else {
                    ui_log_add(&app, "Failed to export FFT");
                }
            }
        } else {
            ImGui::TextUnformatted("FFT buffer too small");
        }
    } else {
        ImGui::TextUnformatted("No FFT data available");
    }
}

void draw_scope_panel(UiSession& ui) {
    if (!ImGui::BeginTabBar("ScopeTabs", ImGuiTabBarFlags_None)) return;
    if (ImGui::BeginTabItem("Scope")) {
        draw_scope_tab(ui);
        ImGui::EndTabItem();
    }
    if (ImGui::BeginTabItem("FFT")) {
        draw_fft_tab(ui);
        ImGui::EndTabItem();
    }
    ImGui::EndTabBar();
}
