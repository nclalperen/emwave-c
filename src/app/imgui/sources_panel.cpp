#include "sources_panel.h"

#include "viewport.h"

#include "expr.h"
#include "sources.h"
#include "imgui_internal.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>

static void clear_runtime_source(SimulationState* sim, int idx);

static const char* source_type_label(SourceType t) {
    switch (t) {
        case SRC_CW:           return "CW";
        case SRC_GAUSS_PULSE:  return "Gaussian";
        case SRC_RICKER:       return "Ricker";
        case SRC_EXPR:         return "Expr";
        default:               return "Unknown";
    }
}

static const char* source_field_label(SourceFieldType f) {
    switch (f) {
        case SRC_FIELD_EZ: return "Ez";
        case SRC_FIELD_HX: return "Hx";
        case SRC_FIELD_HY: return "Hy";
        default:           return "Ez";
    }
}

static void free_source_expression(Source* s) {
    if (!s || !s->expr_program) return;
    expr_free((ExprProgram*)s->expr_program);
    s->expr_program = NULL;
}

/* A formula whose value dies out is a pulse. One that has died out after 1000 periods counts. */
static bool formula_is_pulse(const ExprProgram* program, double amp, double freq) {
    for (int k = 0; k < 64; ++k) {
        const double t = (1000.0 + 0.37 * k) / freq;
        if (!(std::fabs(expr_eval(program, t, amp, freq)) <= 1e-12)) return false;
    }
    return true;
}

/* The formula with its time t counted from `start`, and 0 before it: (x + |x|) / 2 is x, but never negative. */
static std::string formula_from(const char* text, double start) {
    char shifted[96];
    std::snprintf(shifted, sizeof(shifted), "(((t - %.17g) + abs(t - %.17g)) / 2)", start, start);
    auto in_word = [](char c) { return std::isalnum((unsigned char)c) || c == '_'; };
    std::string out;
    for (const char* p = text; *p; ++p) {
        const bool is_t = *p == 't' && !in_word(p[1]) && (p == text || !in_word(p[-1]));
        if (is_t) out += shifted;
        else out += *p;
    }
    return out;
}

ExprProgram* compile_source_formula(const Source& source, char* errbuf, int errbuf_len) {
    ExprProgram* program = nullptr;
    if (!expr_compile(source.expr_text, &program, errbuf, errbuf_len)) return nullptr;
    if (source.place_time <= 0.0 || !formula_is_pulse(program, source.amp, source.freq)) return program;
    ExprProgram* from_start = nullptr;
    if (!expr_compile(formula_from(source.expr_text, source.place_time).c_str(), &from_start, errbuf, errbuf_len)) {
        return program;
    }
    expr_free(program);
    return from_start;
}

static void apply_source_spec_to_runtime_at_time(SimulationState* sim,
                                                 int idx,
                                                 const SourceConfigSpec* spec,
                                                 double current_time) {
    if (!sim || !spec) return;
    if (idx < 0 || idx >= MAX_SRC) return;
    Source* dst = &sim->sources[idx];
    dst->active = spec->active;
    dst->type = spec->type;
    dst->field = spec->field;
    dst->amp = spec->amp;
    dst->freq = spec->freq;
    dst->sigma2 = (spec->sigma2 < 1.0) ? 1.0 : spec->sigma2;
    dst->ix = normalized_to_cell_index(spec->x, sim->nx);
    dst->iy = normalized_to_cell_index(spec->y, sim->ny);
    std::strncpy(dst->expr_text, spec->expr, SOURCE_EXPR_MAX_LEN);
    dst->expr_text[SOURCE_EXPR_MAX_LEN - 1] = '\0';
    free_source_expression(dst);
    source_reparam_at_time(dst, current_time);
    if (dst->type == SRC_EXPR && dst->expr_text[0] != '\0') {
        char errbuf[128];
        dst->expr_program = compile_source_formula(*dst, errbuf, (int)sizeof(errbuf));
        if (!dst->expr_program) {
            std::fprintf(stderr, "Source expr compile failed (idx=%d): %s\n",
                         idx,
                         (errbuf[0] != '\0') ? errbuf : "unknown error");
        }
    }
}

static void apply_source_spec_to_runtime(SimulationState* sim,
                                         int idx,
                                         const SourceConfigSpec* spec) {
    double current_time = sim ? ((double)sim->timestep * sim->dt) : 0.0;
    apply_source_spec_to_runtime_at_time(sim, idx, spec, current_time);
}

void toggle_source_active(SimulationState* sim, WizardState* wizard, int idx) {
    if (!sim || !wizard) return;
    if (idx < 0 || idx >= wizard->cfg.source_count) return;
    SourceConfigSpec* spec = &wizard->cfg.source_configs[idx];
    spec->active = spec->active ? 0 : 1;
    apply_source_spec_to_runtime(sim, idx, spec);
}

void reapply_all_sources(SimulationState* sim, WizardState* wizard) {
    if (!sim || !wizard) return;
    int count = wizard->cfg.source_count;
    if (count < 0) count = 0;
    if (count > MAX_SRC) count = MAX_SRC;
    for (int i = 0; i < count; ++i) {
        apply_source_spec_to_runtime(sim, i, &wizard->cfg.source_configs[i]);
    }
    for (int k = count; k < MAX_SRC; ++k) {
        clear_runtime_source(sim, k);
    }
}

static void clear_runtime_source(SimulationState* sim, int idx) {
    if (!sim || idx < 0 || idx >= MAX_SRC) return;
    Source* dst = &sim->sources[idx];
    dst->active = 0;
    free_source_expression(dst);
    dst->expr_text[0] = '\0';
}

static void create_new_source(WizardState* wizard, SimulationState* sim, AppState* app) {
    if (!wizard || !sim) return;
    int count = wizard->cfg.source_count;
    if (count >= MAX_SRC) return;
    SourceConfigSpec* spec = &wizard->cfg.source_configs[count];
    spec->active = 1;
    spec->type = SRC_CW;
    spec->field = SRC_FIELD_EZ;
    spec->x = 0.5;
    spec->y = 0.5;
    spec->amp = 1.0;
    spec->freq = 1.0e9;
    spec->sigma2 = 4.0;
    spec->expr[0] = '\0';
    wizard->cfg.source_count = count + 1;
    apply_source_spec_to_runtime(sim, count, spec);
    if (app) {
        app->selected_source = count;
        ui_log_add(app, "Added source #%d", count);
    }
}

void create_new_source_at(WizardState* wizard,
                          SimulationState* sim,
                          AppState* app,
                          int ix,
                          int iy) {
    if (!wizard || !sim) return;
    if (ix < 0 || iy < 0 || ix >= sim->nx || iy >= sim->ny) return;
    int count = wizard->cfg.source_count;
    if (count >= MAX_SRC) return;
    SourceConfigSpec* spec = &wizard->cfg.source_configs[count];
    spec->active = 1;
    spec->type = SRC_CW;
    spec->field = SRC_FIELD_EZ;
    spec->amp = 1.0;
    spec->freq = sim->freq > 0.0 ? sim->freq : 1.0e9;
    spec->sigma2 = 4.0;
    spec->expr[0] = '\0';

    double nx1 = (sim->nx > 1) ? (double)(sim->nx - 1) : 1.0;
    double ny1 = (sim->ny > 1) ? (double)(sim->ny - 1) : 1.0;
    spec->x = (double)ix / nx1;
    spec->y = (double)iy / ny1;

    wizard->cfg.source_count = count + 1;
    apply_source_spec_to_runtime(sim, count, spec);
    if (app) {
        app->selected_source = count;
        ui_log_add(app, "Added source #%d at (%d, %d)", count, ix, iy);
    }
}

void delete_source_at(WizardState* wizard, SimulationState* sim, AppState* app, int idx) {
    if (!wizard || !sim) return;
    int count = wizard->cfg.source_count;
    if (idx < 0 || idx >= count) return;
    for (int i = idx; i < count - 1; ++i) {
        wizard->cfg.source_configs[i] = wizard->cfg.source_configs[i + 1];
        apply_source_spec_to_runtime(sim, i, &wizard->cfg.source_configs[i]);
    }
    wizard->cfg.source_count = count - 1;
    clear_runtime_source(sim, wizard->cfg.source_count);
    if (app) {
        if (app->selected_source >= wizard->cfg.source_count) {
            app->selected_source = wizard->cfg.source_count - 1;
        }
        ui_log_add(app, "Deleted source #%d", idx);
    }
}

/* Sources panel ----------------------------------------------------------- */
void draw_sources_panel(SimulationState* sim, WizardState& wizard, AppState* app) {
    if (!sim || !app) return;
    ImGui::SetNextItemOpen(true, ImGuiCond_Once);
    if (!ImGui::CollapsingHeader("Sources")) return;

    ImGui::Indent();
    int count = wizard.cfg.source_count;
    if (count < 0) count = 0;
    if (count > MAX_SRC) count = MAX_SRC;
    wizard.cfg.source_count = count;

    if (count == 0) {
        app->selected_source = -1;
    } else {
        if (app->selected_source < 0) app->selected_source = 0;
        if (app->selected_source >= count) app->selected_source = count - 1;
    }

    ImGui::Text("Configured: %d / %d", count, MAX_SRC);
    ImGui::SameLine();
    bool can_add = (count < MAX_SRC);
    if (!can_add) ImGui::BeginDisabled();
    if (ImGui::Button("+ New Source")) {
        create_new_source(&wizard, sim, app);
        count = wizard.cfg.source_count;
    }
    if (!can_add) {
        ImGui::EndDisabled();
        ImGui::SameLine();
        ImGui::TextDisabled("Max reached");
    }
    ImGui::Separator();

    if (count == 0) {
        ImGui::TextDisabled("No sources configured.");
    } else {
        ImGui::TextUnformatted("Source list");
        ImGui::Indent();
        for (int i = 0; i < count; ++i) {
            SourceConfigSpec& spec = wizard.cfg.source_configs[i];
            ImGui::PushID(i);
            char label[64];
            std::snprintf(label,
                          sizeof(label),
                          "#%d %s",
                          i,
                          source_type_label(spec.type));
            bool selected = (app->selected_source == i);
            if (ImGui::Selectable(label, selected, ImGuiSelectableFlags_AllowOverlap)) {
                app->selected_source = i;
            }
            ImGui::SameLine();
            bool active = spec.active != 0;
            if (ImGui::Checkbox("##active", &active)) {
                spec.active = active ? 1 : 0;
                apply_source_spec_to_runtime(sim, i, &spec);
            }
            ImGui::SameLine();
            ImGui::Text("%s", source_field_label(spec.field));
            ImGui::SameLine();
            ImGui::TextDisabled("Pos: (%.2f, %.2f)", spec.x, spec.y);
            ImGui::PopID();
        }
        ImGui::Unindent();
    }

    int idx = app->selected_source;
    if (idx >= 0 && idx < count) {
        SourceConfigSpec& spec = wizard.cfg.source_configs[idx];
        ImGui::Separator();
        ImGui::Text("Source #%d", idx);
        ImGui::Indent();

        const char* types[] = {"CW", "Gaussian", "Ricker", "Expr"};
        int type_idx = (int)spec.type;
        if (type_idx < 0 || type_idx >= (int)IM_ARRAYSIZE(types)) type_idx = 0;
        if (ImGui::Combo("Type", &type_idx, types, IM_ARRAYSIZE(types))) {
            spec.type = (SourceType)type_idx;
                    apply_source_spec_to_runtime(sim, idx, &spec);
                }

        const char* field_items[] = {"Ez", "Hx", "Hy"};
        int field_idx = (int)spec.field;
        if (field_idx < 0 || field_idx >= (int)IM_ARRAYSIZE(field_items)) field_idx = 0;
        if (ImGui::Combo("Field", &field_idx, field_items, IM_ARRAYSIZE(field_items))) {
            spec.field = (SourceFieldType)field_idx;
            apply_source_spec_to_runtime(sim, idx, &spec);
        }

        float norm_x = (float)spec.x;
        if (ImGui::SliderFloat("X (0-1)", &norm_x, 0.0f, 1.0f, "%.3f")) {
            spec.x = clamp01(norm_x);
            apply_source_spec_to_runtime(sim, idx, &spec);
        }
        float norm_y = (float)spec.y;
        if (ImGui::SliderFloat("Y (0-1)", &norm_y, 0.0f, 1.0f, "%.3f")) {
            spec.y = clamp01(norm_y);
            apply_source_spec_to_runtime(sim, idx, &spec);
        }
        const Source& runtime_src = sim->sources[idx];
        ImGui::TextDisabled("Grid cell: (%d, %d)", runtime_src.ix, runtime_src.iy);
        // Runtime debug for pulse troubleshooting
        double sample_val = source_time_value(&runtime_src, sim->timestep, sim->dt);
        ImGui::TextDisabled("Runtime: type=%s f=%.3e Hz t0=%.3e tau=%.3e sample=%.3e",
                            source_type_label(runtime_src.type),
                            runtime_src.freq,
                            runtime_src.t0,
                            runtime_src.tau,
                            sample_val);

        double amp = spec.amp;
        if (ImGui::InputDouble("Amplitude", &amp, 0.1, 1.0, "%.3f")) {
            spec.amp = amp;
            apply_source_spec_to_runtime(sim, idx, &spec);
        }
        double freq = spec.freq;
        if (ImGui::InputDouble("Frequency (Hz)", &freq, 1e6, 1e8, "%.3e")) {
            if (freq > 0.0) {
                spec.freq = freq;
                apply_source_spec_to_runtime(sim, idx, &spec);
            }
        }

        if (spec.type == SRC_GAUSS_PULSE || spec.type == SRC_RICKER) {
            double sigma = spec.sigma2;
        if (ImGui::InputDouble("Sigma^2 (cells^2)", &sigma, 0.1, 1.0, "%.3f")) {
            if (sigma < 0.1) sigma = 0.1;
            spec.sigma2 = sigma;
            apply_source_spec_to_runtime(sim, idx, &spec);
        }
    } else {
        ImGui::TextDisabled("Sigma^2 applies to Gaussian/Ricker pulses.");
    }

        if (spec.type == SRC_EXPR) {
            if (ImGui::InputTextMultiline("Expression",
                                          spec.expr,
                                          SOURCE_EXPR_MAX_LEN,
                                          ImVec2(-1.0f, ImGui::GetTextLineHeight() * 4))) {
                apply_source_spec_to_runtime(sim, idx, &spec);
            }
            ImGui::TextDisabled("Variables: t (s), amp, freq, pi");

            if (spec.expr[0] != '\0') {
                char errbuf[128];
                ExprProgram* prog = nullptr;
                if (expr_compile(spec.expr, &prog, errbuf, sizeof(errbuf))) {
                    const int N = 128;
                    float values[N];
                    double period = (spec.freq > 0.0) ? (1.0 / spec.freq) : 1e-9;
                    double t_max = (period > 0.0) ? 3.0 * period : 3e-9;
                    double vmin = 0.0;
                    double vmax = 0.0;
                    bool first = true;
                    for (int k = 0; k < N; ++k) {
                        double t = t_max * (double)k / (double)(N - 1);
                        double v = expr_eval(prog, t, spec.amp, spec.freq);
                        values[k] = (float)v;
                        if (first) {
                            vmin = vmax = v;
                            first = false;
                        } else {
                            if (v < vmin) vmin = v;
                            if (v > vmax) vmax = v;
                        }
                    }
                    float ymin = (float)vmin;
                    float ymax = (float)vmax;
                    if (ymin == ymax) {
                        ymin -= 1.0f;
                        ymax += 1.0f;
                    }
                    ImGui::PlotLines("Preview", values, N, 0, nullptr, ymin, ymax,
                                     ImVec2(-1.0f, ImGui::GetTextLineHeight() * 5));
                    expr_free(prog);
                } else {
                    ImGui::TextColored(ImVec4(1.0f, 0.5f, 0.5f, 1.0f),
                                       "Expression error: %s",
                                       errbuf);
                }
            }
        }

        ImGui::Separator();
        if (ImGui::Button("Delete Source")) {
            ImGui::OpenPopup("delete_source_popup");
        }
        bool delete_popup_open =
            ImGui::BeginPopupModal("delete_source_popup", nullptr, ImGuiWindowFlags_AlwaysAutoResize);
        if (delete_popup_open) {
            ImGui::Text("Delete source #%d?", idx);
            if (ImGui::Button("Delete", ImVec2(120, 0))) {
                delete_source_at(&wizard, sim, app, idx);
                ImGui::CloseCurrentPopup();
            }
            ImGui::SameLine();
            if (ImGui::Button("Cancel", ImVec2(120, 0))) {
                ImGui::CloseCurrentPopup();
            }
            ImGui::EndPopup();
        }
        ImGui::Unindent();
    }
    ImGui::Unindent();
}

int find_source_at_position(const SimulationState* sim, int gx, int gy, int tolerance) {
    if (!sim) return -1;
    if (tolerance < 0) tolerance = 0;
    int tol2 = tolerance * tolerance;
    for (int i = 0; i < MAX_SRC; ++i) {
        if (!sim->sources[i].active) continue;
        int sx = sim->sources[i].ix;
        int sy = sim->sources[i].iy;
        int dx = gx - sx;
        int dy = gy - sy;
        if (dx * dx + dy * dy <= tol2) {
            return i;
        }
    }
    return -1;
}

/* Fills the text of the Expression tab. The pulses are centred one period after their start, as those of the Basic tab. */
static void write_expression_template(AppState& app, int tmpl) {
    char* expr = app.new_source_expr;
    const size_t size = sizeof(app.new_source_expr);
    switch (tmpl) {
        case 0:
            std::snprintf(expr, size, "amp * sin(2*pi*freq*t)");
            break;
        case 1:
            std::snprintf(expr, size, "amp * sin((2*pi*freq)*t)");
            break;
        case 2:
            // exp() has brackets of its own because the parser reads exp(a) * b as exp(a * b)
            std::snprintf(expr, size,
                          "amp * (exp(-0.5*(freq*t - 1)^2)) * sin(2*pi*(freq*t - 1))");
            break;
        case 3:
            std::snprintf(expr, size,
                          "amp * (1 - 2*(pi*(freq*t - 1))^2) * exp(-(pi*(freq*t - 1))^2)");
            break;
        default:
            expr[0] = '\0';
            break;
    }
}

/* Basic and Expression tabs of the New Source modal. */
static void draw_new_source_tabs(AppState& app) {
    if (ImGui::BeginTabBar("NewSourceTabs")) {
        if (ImGui::BeginTabItem("Basic")) {
            app.new_source_tab = 0;
            // ensure expression is ignored when using Basic tab
            app.new_source_expr[0] = '\0';
            const char* type_names[] = {"Continuous wave", "Gaussian pulse", "Ricker wavelet"};
            int type_idx = app.new_source_type;
            if (type_idx < 0 || type_idx > 2) type_idx = 0;
            ImGui::Combo("Type", &type_idx, type_names, IM_ARRAYSIZE(type_names));
            app.new_source_type = type_idx;

            ImGui::SliderFloat("Amplitude A", &app.new_source_amp, 0.0f, 10.0f, "%.3f");
            float f_ghz = app.new_source_freq_ghz;
            if (f_ghz <= 0.0f) f_ghz = 1.0f;
            if (ImGui::SliderFloat("Frequency f (GHz)", &f_ghz, 0.001f, 20.0f, "%.3f", ImGuiSliderFlags_Logarithmic)) {
                if (f_ghz <= 0.0f) f_ghz = 0.001f;
                app.new_source_freq_ghz = f_ghz;
            }
            ImGui::SliderFloat("Sigma^2 (footprint)", &app.new_source_sigma2, 0.1f, 10.0f, "%.2f");
            ImGui::Spacing();
            ImGui::TextDisabled("Amplitude and frequency are amp and freq\n"
                                "in expression mode.");
            ImGui::EndTabItem();
        }
        if (ImGui::BeginTabItem("Expression")) {
            app.new_source_tab = 1;
            const char* tmpl_names[] = {
                "A * sin(2*pi*f*t)",
                "A * sin(omega*t)",
                "Gaussian envelope",
                "Ricker wavelet",
                "Custom (blank)"
            };
            const int blank = IM_ARRAYSIZE(tmpl_names) - 1;
            // An empty text is no template, whatever was chosen for the source before
            if (!app.new_source_expr[0]) app.new_source_template = blank;
            const int tmpl = std::clamp(app.new_source_template, 0, blank);
            if (ImGui::BeginCombo("Template", tmpl_names[tmpl])) {
                for (int i = 0; i <= blank; ++i) {
                    if (ImGui::Selectable(tmpl_names[i], i == tmpl)) {
                        app.new_source_template = i;
                        write_expression_template(app, i);
                    }
                    if (i == tmpl) ImGui::SetItemDefaultFocus();
                }
                ImGui::EndCombo();
            }
            ImGui::TextDisabled("Variables: t (s, for a pulse since its start), amp (A), freq (f, in Hz), pi.\n"
                                "omega is 2*pi*freq. Functions: sin, cos, exp, sqrt, abs.");
            ImGui::InputTextMultiline("##src_expr",
                                      app.new_source_expr,
                                      sizeof(app.new_source_expr),
                                      ImVec2(480.0f, 140.0f));
            ImGui::EndTabItem();
        }
        ImGui::EndTabBar();
    }
}

static void add_source_from_modal(UiSession& ui) {
    AppState& app = ui.app;
    WizardState& wizard = ui.wizard;
    SimulationState* sim = ui.sim;
    if (sim && wizard.cfg.source_count < MAX_SRC) {
        int idx = wizard.cfg.source_count;
        SourceConfigSpec* spec = &wizard.cfg.source_configs[idx];
        spec->active = 1;
        spec->amp = (double)app.new_source_amp;
        spec->freq = (double)app.new_source_freq_ghz * 1e9;
        spec->sigma2 = (double)app.new_source_sigma2;
        int fidx = app.new_source_field;
        if (fidx < 0 || fidx > 2) fidx = 0;
        spec->field = (SourceFieldType)fidx;
        bool use_expr = (app.new_source_tab == 1);

        int ix = app.new_source_cell_i;
        int iy = app.new_source_cell_j;
        if (ix < 0) ix = 0;
        if (iy < 0) iy = 0;
        if (ix >= sim->nx) ix = sim->nx - 1;
        if (iy >= sim->ny) iy = sim->ny - 1;
        double nx1 = (sim->nx > 1) ? (double)(sim->nx - 1) : 1.0;
        double ny1 = (sim->ny > 1) ? (double)(sim->ny - 1) : 1.0;
        spec->x = (double)ix / nx1;
        spec->y = (double)iy / ny1;

        if (use_expr && app.new_source_expr[0] != '\0') {
            spec->type = SRC_EXPR;
            std::strncpy(spec->expr, app.new_source_expr, SOURCE_EXPR_MAX_LEN - 1);
            spec->expr[SOURCE_EXPR_MAX_LEN - 1] = '\0';
        } else {
            int t = app.new_source_type;
            if (t < 0 || t > (int)SRC_RICKER) t = (int)SRC_CW;
            spec->type = (SourceType)t;
            spec->expr[0] = '\0';
        }

        wizard.cfg.source_count = idx + 1;
        double current_time = (double)sim->timestep * sim->dt;
        apply_source_spec_to_runtime_at_time(sim, idx, spec, current_time);
        sim->sources[idx].active = 1;
        app.selected_source = idx;
        app.show_sources_panel = true;
        ui_log_add(&app,
                   "Added source #%d at cell (%d, %d)",
                   idx,
                   app.new_source_cell_i,
                   app.new_source_cell_j);
    } else {
        ui_log_add(&app,
                   "Cannot add source: maximum number of sources (%d) reached.",
                   MAX_SRC);
    }
}

void draw_new_source_modal(UiSession& ui) {
    AppState& app = ui.app;
    ImGuiViewport* main_viewport = ImGui::GetMainViewport();
    if (app.new_source_request_open) {
        ImGui::OpenPopup("New Source");
        app.new_source_modal_open = true;
        app.placing_source = false; // stop placement preview while the modal is up
        app.new_source_request_open = false;
    }
    bool new_source_popup_open = ImGui::IsPopupOpen("New Source", ImGuiPopupFlags_AnyPopupId);
    if (new_source_popup_open) {
        ImGui::SetNextWindowSize(ImVec2(520.0f, 0.0f), ImGuiCond_FirstUseEver);
        ImGui::SetNextWindowPos(ImVec2(main_viewport->Pos.x + main_viewport->Size.x * 0.5f,
                                       main_viewport->Pos.y + main_viewport->Size.y * 0.5f),
                                ImGuiCond_FirstUseEver,
                                ImVec2(0.5f, 0.5f));
    }
    bool popup_open_flag = true;
    bool new_source_begin = ImGui::BeginPopupModal("New Source",
                                                   &popup_open_flag,
                                                   ImGuiWindowFlags_AlwaysAutoResize |
                                                   ImGuiWindowFlags_NoSavedSettings);
    if (new_source_begin) {
        // Force-enable this window in case any disabled scope leaked in
        ImGui::PushItemFlag(ImGuiItemFlags_Disabled, false);
        ImGui::PushStyleVar(ImGuiStyleVar_Alpha, 1.0f);

        // Instrumentation: report ImGui state to diagnose frozen modal
        ImGuiIO& io = ImGui::GetIO();
        ImGuiContext& g = *ImGui::GetCurrentContext();
        ImGui::TextDisabled("Debug: DisabledStack=%d Focused=%d Hovered=%d CaptureMouse=%d CaptureKeyboard=%d",
                            g.DisabledStackSize,
                            ImGui::IsWindowFocused() ? 1 : 0,
                            ImGui::IsWindowHovered(ImGuiHoveredFlags_AnyWindow) ? 1 : 0,
                            io.WantCaptureMouse ? 1 : 0,
                            io.WantCaptureKeyboard ? 1 : 0);

        ImGui::Text("Place new source");
        ImGui::Separator();
        ImGui::Text("Cell: (%d, %d)",
                    app.new_source_cell_i,
                    app.new_source_cell_j);

        int field_idx = app.new_source_field;
        ImGui::Separator();
        ImGui::Text("Field:");
        ImGui::SameLine();
        ImGui::RadioButton("Ez", &field_idx, 0);
        ImGui::SameLine();
        ImGui::RadioButton("Hx", &field_idx, 1);
        ImGui::SameLine();
        ImGui::RadioButton("Hy", &field_idx, 2);
        if (field_idx < 0 || field_idx > 2) field_idx = 0;
        app.new_source_field = field_idx;

        draw_new_source_tabs(app);

        ImGui::Separator();
        bool want_add = false;
        bool want_cancel = false;
        if (ImGui::Button("Add", ImVec2(120.0f, 0.0f))) {
            want_add = true;
        }
        ImGui::SameLine();
        if (ImGui::Button("Cancel", ImVec2(120.0f, 0.0f))) {
            want_cancel = true;
        }

        if (want_add) {
            add_source_from_modal(ui);

            app.placing_source = false;
            app.new_source_modal_open = false;
            new_source_popup_open = false;
            ui.paused = app.new_source_pause_was_paused;
            ImGui::CloseCurrentPopup();
        }

        if (want_cancel) {
            app.placing_source = false;
            app.new_source_modal_open = false;
            new_source_popup_open = false;
            ui.paused = app.new_source_pause_was_paused;
            ImGui::CloseCurrentPopup();
        }

        ImGui::PopStyleVar();
        ImGui::PopItemFlag();
        ImGui::EndPopup();
    }
    if ((!popup_open_flag || !new_source_popup_open) && app.new_source_modal_open) {
        app.new_source_modal_open = false;
        app.placing_source = false;
        app.placing_block = false;
        ui.paused = app.new_source_pause_was_paused;
    }
}
