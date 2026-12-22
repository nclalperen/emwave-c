#include "materials_panel.h"

#include "viewport.h"

#include "materials.h"
#include "core/material_library.h"
#include "imgui_internal.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstring>

void create_block_at(WizardState* wizard,
                     SimulationBootstrap* bootstrap,
                     SimulationState* sim,
                     AppState* app,
                     int ix,
                     int iy) {
    if (!wizard || !sim || !bootstrap) return;
    if (ix < 0 || iy < 0 || ix >= sim->nx || iy >= sim->ny) return;
    if (wizard->cfg.material_rect_count >= CONFIG_MAX_MATERIAL_RECTS) return;

    int idx = wizard->cfg.material_rect_count;
    MaterialRectSpec& r = wizard->cfg.material_rects[idx];
    double nx_d = (double)sim->nx;
    double ny_d = (double)sim->ny;
    r.x0 = (double)ix / nx_d;
    r.x1 = (double)(ix + 1) / nx_d;
    r.y0 = (double)iy / ny_d;
    r.y1 = (double)(iy + 1) / ny_d;
    r.epsr = 4.0;
    r.sigma = 0.0;
    r.tag = 0;
    wizard->cfg.material_rect_count = idx + 1;
    apply_wizard_materials_to_sim(*wizard, bootstrap, sim);
    if (app) {
        app->selected_block = idx;
        ui_log_add(app, "Added block at (%d, %d)", ix, iy);
    }
}

static const Material* guess_material_for_rect(const MaterialRectSpec& r) {
    const Material* best = nullptr;
    double best_score = 1e9;
    int mat_count = material_library_get_count();
    for (int i = 0; i < mat_count; ++i) {
        const Material* mat = material_library_get_by_index(i);
        if (!mat) continue;
        if (r.tag == 1) {
            if (mat->type == MAT_TYPE_PEC) return mat;
            continue;
        }
        if (r.tag == 2) {
            if (mat->type == MAT_TYPE_PMC) return mat;
            continue;
        }
        if (mat->type == MAT_TYPE_PEC || mat->type == MAT_TYPE_PMC) continue;
        double diff = std::fabs(mat->epsilon_r - r.epsr);
        if (diff < best_score) {
            best_score = diff;
            best = mat;
        }
    }
    return best;
}

static void apply_material_to_rect(MaterialRectSpec* rect, const Material* mat) {
    if (!rect || !mat) return;
    if (mat->type == MAT_TYPE_PEC) {
        rect->tag = 1;
        rect->epsr = 1.0;
        rect->sigma = mat->conductivity;
    } else if (mat->type == MAT_TYPE_PMC) {
        rect->tag = 2;
        rect->epsr = 1.0;
        rect->sigma = 0.0;
    } else {
        rect->tag = 0;
        rect->epsr = mat->epsilon_r;
        rect->sigma = mat->conductivity;
    }
}

static void remove_block(WizardState* wizard,
                         SimulationBootstrap* bootstrap,
                         SimulationState* sim,
                         AppState* app,
                         int idx) {
    if (!wizard || idx < 0 || idx >= wizard->cfg.material_rect_count) return;
    for (int j = idx; j < wizard->cfg.material_rect_count - 1; ++j) {
        wizard->cfg.material_rects[j] = wizard->cfg.material_rects[j + 1];
    }
    wizard->cfg.material_rect_count--;
    if (bootstrap && sim) {
        apply_wizard_materials_to_sim(*wizard, bootstrap, sim);
    }
    if (app) {
        ui_log_add(app, "Deleted block #%d", idx);
    }
}

typedef struct {
    int material_id;
    const char* material_name;
    int cell_count;
    float percentage;
} MaterialStats;

static int get_material_statistics(const SimulationState* sim, MaterialStats* stats, int max_stats) {
    (void)sim;
    (void)stats;
    (void)max_stats;
    /* Placeholder until simulation tracks material IDs explicitly. */
    return 0;
}

static bool string_contains_case_insensitive(const char* haystack, const char* needle) {
    if (!haystack || !needle) return false;
    if (needle[0] == '\0') return true;
    for (const char* h = haystack; *h; ++h) {
        const char* h_it = h;
        const char* n_it = needle;
        while (*h_it && *n_it) {
            char hc = (char)std::tolower((unsigned char)*h_it);
            char nc = (char)std::tolower((unsigned char)*n_it);
            if (hc != nc) break;
            ++h_it;
            ++n_it;
        }
        if (*n_it == '\0') {
            return true;
        }
    }
    return false;
}

void draw_material_browser(AppState* app, int* active_material_id) {
    if (!app || !app->material_browser_open) return;

    ImGui::SetNextWindowSize(ImVec2(400.0f, 500.0f), ImGuiCond_FirstUseEver);
    if (!ImGui::Begin("Material Browser", &app->material_browser_open)) {
        ImGui::End();
        return;
    }

    ImGui::TextUnformatted("Search:");
    ImGui::SameLine();
    ImGui::SetNextItemWidth(-1.0f);
    ImGui::InputText("##MaterialSearch", app->material_search, sizeof(app->material_search));

    ImGui::Separator();
    ImGui::Checkbox("Metals", &app->filter_metals);
    ImGui::SameLine();
    ImGui::Checkbox("Dielectrics", &app->filter_dielectrics);

    ImGui::Separator();

    ImGui::BeginChild("MaterialList", ImVec2(0, -170.0f), true);

    int mat_count = material_library_get_count();
    const bool has_query = (app->material_search[0] != '\0');

    for (int i = 0; i < mat_count; ++i) {
        const Material* mat = material_library_get_by_index(i);
        if (!mat) continue;

        if (mat->category == MAT_CAT_METAL && !app->filter_metals) continue;
        if (mat->category == MAT_CAT_DIELECTRIC && !app->filter_dielectrics) continue;

        if (has_query && !string_contains_case_insensitive(mat->name, app->material_search)) {
            continue;
        }

        ImVec4 color = ImVec4(
            mat->color_r / 255.0f,
            mat->color_g / 255.0f,
            mat->color_b / 255.0f,
            1.0f
        );

        ImGui::PushStyleColor(ImGuiCol_Text, color);
        ImGui::Bullet();
        ImGui::PopStyleColor();
        ImGui::SameLine();

        bool is_selected = (app->selected_material_id == mat->id);
        if (ImGui::Selectable(mat->name, is_selected, ImGuiSelectableFlags_SpanAvailWidth)) {
            app->selected_material_id = mat->id;
        }

        char prop_buf[64];
        if (mat->type == MAT_TYPE_PEC) {
            std::snprintf(prop_buf, sizeof(prop_buf), "sigma=%.2e S/m", mat->conductivity);
        } else {
            std::snprintf(prop_buf, sizeof(prop_buf), "eps=%.2f", mat->epsilon_r);
        }
        ImGui::SameLine(250.0f);
        ImGui::TextDisabled("%s", prop_buf);
    }

    ImGui::EndChild();

    ImGui::Separator();
    ImGui::TextUnformatted("Selected Material:");

    if (app->selected_material_id >= 0) {
        const Material* sel = material_library_get_by_id(app->selected_material_id);
        if (sel) {
            ImGui::Indent();
            ImVec4 color = ImVec4(
                sel->color_r / 255.0f,
                sel->color_g / 255.0f,
                sel->color_b / 255.0f,
                1.0f
            );
            ImGui::PushStyleColor(ImGuiCol_Text, color);
            ImGui::TextUnformatted(sel->name);
            ImGui::PopStyleColor();

            const char* category_label = (sel->category == MAT_CAT_METAL) ? "Metal" : "Dielectric";
            ImGui::TextDisabled("Category: %s", category_label);

            if (sel->type == MAT_TYPE_PEC) {
                ImGui::Text("sigma = %.2e S/m", sel->conductivity);
            } else {
                ImGui::Text("eps = %.2f", sel->epsilon_r);
                if (sel->tan_delta > 0.0) {
                    ImGui::Text("tan(delta) = %.4f", sel->tan_delta);
                }
            }

            ImGui::TextWrapped("%s", sel->description ? sel->description : "");
            ImGui::Unindent();

            if (ImGui::Button("Use for Painting", ImVec2(-1.0f, 0.0f))) {
                if (active_material_id) {
                    *active_material_id = app->selected_material_id;
                }
                app->paint_material_id = app->selected_material_id;
                app->material_browser_open = false;
            }
        }
    } else {
        ImGui::TextDisabled("No material selected");
    }

    ImGui::End();
}

bool rect_matches_material(const MaterialRectSpec& r, const Material* mat) {
    if (!mat) return false;
    if (r.tag == 1) return mat->type == MAT_TYPE_PEC;
    if (r.tag == 2) return mat->type == MAT_TYPE_PMC;
    if (mat->type == MAT_TYPE_PEC || mat->type == MAT_TYPE_PMC) return false;
    return std::fabs(r.epsr - mat->epsilon_r) < 0.25;
}

void draw_material_legend(AppState* app,
                          SimulationState* sim,
                          WizardState* wizard,
                          SimulationBootstrap* bootstrap) {
    (void)sim;
    if (!app || !wizard || !bootstrap) return;
    if (!app->show_material_legend) return;

    ImGui::SetNextItemOpen(true, ImGuiCond_Once);
    if (!ImGui::CollapsingHeader("Material Legend")) return;

    ImGui::TextUnformatted("Materials in Scene:");
    ImGui::Separator();
    ImGui::BeginChild("LegendList", ImVec2(0.0f, 160.0f), true);

    int mat_count = material_library_get_count();
    for (int i = 0; i < mat_count; ++i) {
        const Material* mat = material_library_get_by_index(i);
        if (!mat) continue;

        ImVec4 color = ImVec4(mat->color_r / 255.0f,
                              mat->color_g / 255.0f,
                              mat->color_b / 255.0f,
                              1.0f);
        ImDrawList* dl = ImGui::GetWindowDrawList();
        ImVec2 p = ImGui::GetCursorScreenPos();
        ImVec2 q = ImVec2(p.x + 16.0f, p.y + 16.0f);
        dl->AddRectFilled(p, q, ImGui::ColorConvertFloat4ToU32(color));
        dl->AddRect(p, q, IM_COL32(90, 90, 90, 255));
        ImGui::Dummy(ImVec2(16.0f, 16.0f));
        ImGui::SameLine();

        bool row_selected = (app->selected_material_id == mat->id);
        if (ImGui::Selectable(mat->name, row_selected, ImGuiSelectableFlags_SpanAvailWidth | ImGuiSelectableFlags_AllowOverlap)) {
            app->selected_material_id = mat->id;
            if (app->auto_filter_blocks_on_select) {
                app->filter_blocks_by_material = true;
            }
            for (int b = 0; b < wizard->cfg.material_rect_count; ++b) {
                if (rect_matches_material(wizard->cfg.material_rects[b], mat)) {
                    app->selected_block = b;
                    break;
                }
            }
        }

        ImGui::SameLine(140.0f);
        if (mat->type == MAT_TYPE_PEC) {
            ImGui::TextDisabled("PEC");
        } else if (mat->type == MAT_TYPE_PMC) {
            ImGui::TextDisabled("PMC");
        } else {
            ImGui::TextDisabled("εᵣ=%.1f", mat->epsilon_r);
        }

        ImGui::SameLine();
        bool can_add = (wizard->cfg.material_rect_count < CONFIG_MAX_MATERIAL_RECTS);
        if (!can_add) ImGui::BeginDisabled();
        char btn_label[32];
        std::snprintf(btn_label, sizeof(btn_label), "Add##%d", mat->id);
        if (ImGui::SmallButton(btn_label)) {
            int idx = wizard->cfg.material_rect_count;
            MaterialRectSpec& r = wizard->cfg.material_rects[idx];
            r.x0 = 0.3;
            r.y0 = 0.3;
            r.x1 = 0.7;
            r.y1 = 0.7;
            apply_material_to_rect(&r, mat);
            wizard->cfg.material_rect_count = idx + 1;
            apply_wizard_materials_to_sim(*wizard, bootstrap, sim);
            app->selected_block = idx;
            // The filter on another material would hide the new block
            const Material* filter = material_library_get_by_id(app->selected_material_id);
            if (!rect_matches_material(r, filter)) app->filter_blocks_by_material = false;
            ui_log_add(app, "Added block #%d from %s", idx, mat->name);
        }
        if (!can_add) ImGui::EndDisabled();
    }

    ImGui::EndChild();
    ImGui::TextDisabled("Legend uses library colors (usage stats coming soon)");
}

static void apply_paint_brush(SimulationState* sim,
                              int gx,
                              int gy,
                              int brush_radius,
                              int paint_type,
                              double eps) {
    if (!sim) return;
    if (brush_radius < 0) brush_radius = 0;

    int nx = sim->nx;
    int ny = sim->ny;

    int r = brush_radius;
    int r2 = r * r;
    for (int di = -r; di <= r; ++di) {
        int i = gx + di;
        if (i < 0 || i >= nx) continue;
        for (int dj = -r; dj <= r; ++dj) {
            int j = gy + dj;
            if (j < 0 || j >= ny) continue;
            if (di * di + dj * dj <= r2) {
                paint_material_at(sim, i, j, paint_type, eps);
            }
        }
    }
}

static void blocks_paint_pec(SimulationState* sim, int gx, int gy, int brush_radius) {
    apply_paint_brush(sim, gx, gy, brush_radius, 1, 1.0);
}

static void blocks_paint_pmc(SimulationState* sim, int gx, int gy, int brush_radius) {
    apply_paint_brush(sim, gx, gy, brush_radius, 2, 1.0);
}

static void blocks_paint_dielectric(SimulationState* sim,
                                    int gx,
                                    int gy,
                                    int brush_radius,
                                    double epsr) {
    apply_paint_brush(sim, gx, gy, brush_radius, 3, epsr);
}

void apply_selected_paint(SimulationState* sim,
                          int gx,
                          int gy,
                          int brush_radius,
                          int paint_material_type,
                          double paint_epsilon) {
    if (!sim) return;
    switch (paint_material_type) {
        case 0:
            blocks_paint_pec(sim, gx, gy, brush_radius);
            break;
        case 1:
            blocks_paint_pmc(sim, gx, gy, brush_radius);
            break;
        case 2:
        default:
            blocks_paint_dielectric(sim, gx, gy, brush_radius, paint_epsilon);
            break;
    }
}

void apply_paint_with_material(SimulationState* sim,
                               int gx,
                               int gy,
                               int brush_radius,
                               int material_id) {
    if (!sim) return;
    const Material* mat = material_library_get_by_id(material_id);
    if (!mat) return;

    int paint_type = 0;
    double epsilon = 1.0;

    switch (mat->type) {
        case MAT_TYPE_PEC:
            paint_type = 1;
            epsilon = 1.0;
            break;
        case MAT_TYPE_PMC:
            paint_type = 2;
            epsilon = 1.0;
            break;
        case MAT_TYPE_DIELECTRIC:
        case MAT_TYPE_LOSSY_DIEL:
        default:
            paint_type = 3;
            epsilon = mat->epsilon_r;
            break;
    }

    apply_paint_brush(sim, gx, gy, brush_radius, paint_type, epsilon);
}

void apply_wizard_materials_to_sim(const WizardState& wizard,
                                   SimulationBootstrap* bootstrap,
                                   SimulationState* sim) {
    if (!bootstrap || !sim) return;

    int count = wizard.cfg.material_rect_count;
    if (count < 0) count = 0;
    if (count > CONFIG_MAX_MATERIAL_RECTS) count = CONFIG_MAX_MATERIAL_RECTS;

    bootstrap->config.material_rect_count = count;
    sim->config.material_rect_count = count;
    for (int i = 0; i < count; ++i) {
        bootstrap->config.material_rects[i] = wizard.cfg.material_rects[i];
        sim->config.material_rects[i] = wizard.cfg.material_rects[i];
    }

    materials_init(sim);
}

void draw_blocks_panel(WizardState& wizard,
                       SimulationBootstrap* bootstrap,
                       SimulationState* sim,
                       AppState* app) {
    ImGui::SetNextItemOpen(true, ImGuiCond_Once);
    if (!ImGui::CollapsingHeader("Materials / Blocks")) return;

    ImGui::Indent();
    int count = wizard.cfg.material_rect_count;
    if (count < 0) count = 0;
    if (count > CONFIG_MAX_MATERIAL_RECTS) count = CONFIG_MAX_MATERIAL_RECTS;
    wizard.cfg.material_rect_count = count;

    ImGui::Text("Blocks: %d / %d", count, CONFIG_MAX_MATERIAL_RECTS);
    ImGui::SameLine();
    bool can_add = (count < CONFIG_MAX_MATERIAL_RECTS);
    if (!can_add) ImGui::BeginDisabled();
    if (ImGui::Button("+ Add Block")) {
        MaterialRectSpec& r = wizard.cfg.material_rects[count];
        r.x0 = 0.25;
        r.y0 = 0.25;
        r.x1 = 0.75;
        r.y1 = 0.75;
        r.epsr = 4.0;
        r.sigma = 0.0;
        r.tag = 0;
        wizard.cfg.material_rect_count = count + 1;
        if (sim && bootstrap) {
            apply_wizard_materials_to_sim(wizard, bootstrap, sim);
        }
        if (app) {
            ui_log_add(app, "Added block #%d (default material)", count);
        }
    }
    if (!can_add) ImGui::EndDisabled();
    ImGui::SameLine();
    if (!can_add) ImGui::BeginDisabled();
    if (ImGui::Button("+ Add Block from Material")) {
        ImGui::OpenPopup("AddBlockMaterialPopup");
    }
    if (!can_add) ImGui::EndDisabled();

    if (ImGui::BeginPopup("AddBlockMaterialPopup")) {
        ImGui::TextUnformatted("Select material:");
        ImGui::Separator();
        int mat_count = material_library_get_count();
        for (int i = 0; i < mat_count; ++i) {
            const Material* mat = material_library_get_by_index(i);
            if (!mat) continue;
            if (ImGui::Selectable(mat->name)) {
                if (wizard.cfg.material_rect_count < CONFIG_MAX_MATERIAL_RECTS) {
                    int idx = wizard.cfg.material_rect_count;
                    MaterialRectSpec& r = wizard.cfg.material_rects[idx];
                    r.x0 = 0.3;
                    r.y0 = 0.3;
                    r.x1 = 0.7;
                    r.y1 = 0.7;
                    apply_material_to_rect(&r, mat);
                    wizard.cfg.material_rect_count = idx + 1;
                    if (sim && bootstrap) {
                        apply_wizard_materials_to_sim(wizard, bootstrap, sim);
                    }
                    if (app) {
                        ui_log_add(app, "Added block #%d (%s)", idx, mat->name);
                    }
                }
                ImGui::CloseCurrentPopup();
            }
        }
        ImGui::EndPopup();
    }
    ImGui::Separator();

    const Material* selected_mat = nullptr;
    if (app && app->selected_material_id >= 0) {
        selected_mat = material_library_get_by_id(app->selected_material_id);
    }

    if (selected_mat) {
        ImGui::Checkbox("Filter by selected material", &app->filter_blocks_by_material);
        ImGui::SameLine();
        ImGui::TextDisabled("Filter: %s", selected_mat->name);
        ImGui::Checkbox("Auto-filter on selection", &app->auto_filter_blocks_on_select);
    } else {
        ImGui::BeginDisabled();
        bool dummy = false;
        ImGui::Checkbox("Filter by selected material", &dummy);
        ImGui::SameLine();
        ImGui::TextDisabled("No material selected");
        ImGui::EndDisabled();
        app->filter_blocks_by_material = false;
    }

    ImGui::Separator();

    if (wizard.cfg.material_rect_count == 0) {
        ImGui::TextDisabled("No material blocks configured.");
    } else {
        for (int i = 0; i < wizard.cfg.material_rect_count; ++i) {
            MaterialRectSpec& r = wizard.cfg.material_rects[i];
            if (app && app->filter_blocks_by_material && selected_mat) {
                if (!rect_matches_material(r, selected_mat)) continue;
            }
            ImGui::PushID(i);
            bool tree_open = ImGui::CollapsingHeader("", ImGuiTreeNodeFlags_DefaultOpen);
            ImGui::SameLine();
            ImGui::Text("Block %d", i);
            if (tree_open) {
                const Material* current_mat = guess_material_for_rect(r);
                ImVec4 color = current_mat
                                   ? ImVec4(current_mat->color_r / 255.0f,
                                            current_mat->color_g / 255.0f,
                                            current_mat->color_b / 255.0f,
                                            1.0f)
                                   : ImVec4(0.8f, 0.8f, 0.8f, 1.0f);
                if (selected_mat && rect_matches_material(r, selected_mat)) {
                    ImGui::PushStyleColor(ImGuiCol_Text, color);
                }
                ImGui::ColorButton("##blkcol",
                                   color,
                                   ImGuiColorEditFlags_NoTooltip |
                                       ImGuiColorEditFlags_NoDragDrop,
                                   ImVec2(16, 16));
                ImGui::SameLine();
                if (selected_mat && rect_matches_material(r, selected_mat)) {
                    ImGui::PopStyleColor();
                }
                const char* combo_label =
                    current_mat ? current_mat->name
                                : (r.tag == 1 ? "PEC"
                                              : (r.tag == 2 ? "PMC" : "Custom"));
                if (ImGui::BeginCombo("Material", combo_label)) {
                    int mat_count = material_library_get_count();
                    for (int m = 0; m < mat_count; ++m) {
                        const Material* mat = material_library_get_by_index(m);
                        if (!mat) continue;
                        bool selected = (current_mat == mat);
                        if (ImGui::Selectable(mat->name, selected)) {
                            apply_material_to_rect(&r, mat);
                            if (sim && bootstrap) {
                                apply_wizard_materials_to_sim(wizard, bootstrap, sim);
                            }
                        }
                        if (selected) ImGui::SetItemDefaultFocus();
                    }
                    ImGui::EndCombo();
                }

                const char* type_items[] = {"Dielectric", "PEC", "PMC"};
                int type_idx = (r.tag == 1) ? 1 : (r.tag == 2) ? 2 : 0;
                if (ImGui::Combo("Type", &type_idx, type_items, IM_ARRAYSIZE(type_items))) {
                    r.tag = (type_idx == 1) ? 1 : (type_idx == 2) ? 2 : 0;
                    if (sim && bootstrap) apply_wizard_materials_to_sim(wizard, bootstrap, sim);
                }

                bool changed = false;
                float x0 = (float)r.x0;
                float y0 = (float)r.y0;
                float x1 = (float)r.x1;
                float y1 = (float)r.y1;
                changed |= ImGui::SliderFloat("x0", &x0, 0.0f, 0.99f, "%.3f");
                changed |= ImGui::SliderFloat("y0", &y0, 0.0f, 0.99f, "%.3f");
                changed |= ImGui::SliderFloat("x1", &x1, 0.0f, 1.0f, "%.3f");
                changed |= ImGui::SliderFloat("y1", &y1, 0.0f, 1.0f, "%.3f");
                if (changed) {
                    r.x0 = clamp01(x0);
                    r.y0 = clamp01(y0);
                    r.x1 = clamp01(x1);
                    r.y1 = clamp01(y1);
                    if (r.x1 < r.x0) r.x1 = r.x0 + 0.01;
                    if (r.y1 < r.y0) r.y1 = r.y0 + 0.01;
                }

                if (sim) {
                    ImGui::TextDisabled("Meters: (%.3f, %.3f) to (%.3f, %.3f)",
                                        r.x0 * sim->lx,
                                        r.y0 * sim->ly,
                                        r.x1 * sim->lx,
                                        r.y1 * sim->ly);
                }

                if (r.tag == 0) {
                    if (ImGui::InputDouble("epsr", &r.epsr, 0.1, 1.0)) changed = true;
                    if (ImGui::InputDouble("sigma", &r.sigma, 0.0, 0.1)) changed = true;
                } else {
                    ImGui::TextDisabled("PEC/PMC override eps/sigma");
                }

                if (changed && sim && bootstrap) {
                    apply_wizard_materials_to_sim(wizard, bootstrap, sim);
                }

                if (ImGui::Button("Delete Block")) {
                    remove_block(&wizard, bootstrap, sim, app, i);
                    ImGui::PopID();
                    break;
                }
            }
            ImGui::PopID();
        }
    }
    ImGui::Unindent();
}

void draw_new_block_modal(UiSession& ui) {
    AppState& app = ui.app;
    WizardState& wizard = ui.wizard;
    SimulationState* sim = ui.sim;
    if (app.new_block_request_open) {
        ImGui::OpenPopup("New Block");
        app.new_block_modal_open = true;
        app.new_block_request_open = false;
    }
    bool new_block_popup_open = ImGui::IsPopupOpen("New Block", ImGuiPopupFlags_AnyPopupId);
    if (new_block_popup_open) {
        ImGui::SetNextWindowSize(ImVec2(420.0f, 0.0f), ImGuiCond_FirstUseEver);
    }
    bool block_popup_flag = true;
    if (ImGui::BeginPopupModal("New Block",
                               &block_popup_flag,
                               ImGuiWindowFlags_AlwaysAutoResize |
                               ImGuiWindowFlags_NoSavedSettings)) {
        float x0 = std::min(app.new_block_x0, app.new_block_x1);
        float x1 = std::max(app.new_block_x0, app.new_block_x1);
        float y0 = std::min(app.new_block_y0, app.new_block_y1);
        float y1 = std::max(app.new_block_y0, app.new_block_y1);
        ImGui::Text("Bounds (norm): x=%.3f..%.3f  y=%.3f..%.3f", x0, x1, y0, y1);
        ImGui::Separator();
        const char* block_types[] = {"Dielectric", "PEC", "PMC"};
        int type_idx = app.new_block_tag;
        if (type_idx < 0 || type_idx > 2) type_idx = 0;
        if (ImGui::Combo("Type", &type_idx, block_types, IM_ARRAYSIZE(block_types))) {
            app.new_block_tag = type_idx;
        }
        if (app.new_block_tag == 0) {
            ImGui::InputFloat("Epsr", &app.new_block_epsr, 0.1f, 1.0f, "%.3f");
            if (app.new_block_epsr < 1.0f) app.new_block_epsr = 1.0f;
            ImGui::InputFloat("Sigma", &app.new_block_sigma, 0.0f, 0.1f, "%.4g");
            if (app.new_block_sigma < 0.0f) app.new_block_sigma = 0.0f;
        } else {
            ImGui::TextDisabled("Conductors ignore epsr/sigma inputs.");
        }
        ImGui::Separator();
        bool add_block = false;
        bool cancel_block = false;
        if (ImGui::Button("Add", ImVec2(120.0f, 0.0f))) add_block = true;
        ImGui::SameLine();
        if (ImGui::Button("Cancel", ImVec2(120.0f, 0.0f))) cancel_block = true;

        if (add_block) {
            if (wizard.cfg.material_rect_count < CONFIG_MAX_MATERIAL_RECTS) {
                int idx = wizard.cfg.material_rect_count;
                MaterialRectSpec& r = wizard.cfg.material_rects[idx];
                r.x0 = x0;
                r.y0 = y0;
                r.x1 = x1;
                r.y1 = y1;
                if (app.new_block_tag == 1) {
                    r.tag = 1; // PEC
                    r.epsr = 1.0;
                    r.sigma = 1e7;
                } else if (app.new_block_tag == 2) {
                    r.tag = 2; // PMC
                    r.epsr = 1.0;
                    r.sigma = 0.0;
                } else {
                    r.tag = 0;
                    r.epsr = app.new_block_epsr;
                    r.sigma = app.new_block_sigma;
                }
                wizard.cfg.material_rect_count = idx + 1;
                apply_wizard_materials_to_sim(wizard, &ui.bootstrap, sim);
                app.selected_block = idx;
                ui_log_add(&app, "Added block #%d", idx);
            } else {
                ui_log_add(&app, "Max blocks reached (%d)", CONFIG_MAX_MATERIAL_RECTS);
            }
            app.new_block_modal_open = false;
            ImGui::CloseCurrentPopup();
        }
        if (cancel_block) {
            app.new_block_modal_open = false;
            ImGui::CloseCurrentPopup();
        }
        ImGui::EndPopup();
    }
    if ((!block_popup_flag || !new_block_popup_open) && app.new_block_modal_open) {
        app.new_block_modal_open = false;
    }
}
