#include "composer.h"

#include "composer_export.h"
#include "composer_render.h"
#include "simulation_session.h"

#include "fdtd_core.h"
#include "ui_render.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <system_error>
#include <vector>

static void clear_composer_preview(AppState* app);

static const char kPickPrompt[] = "Drag over a region in the field";
static const char kRepickPrompt[] = "Pick region for item #";

void composer_add_item(AppState* app,
                       ComposerPage& page,
                       ComposerItemType type,
                       int viewport_idx,
                       ImVec2 pos,
                       ImVec2 size) {
    ComposerItem item{};
    item.id = app->composer_next_item_id++;
    item.type = type;
    item.viewport_idx = viewport_idx;
    item.pos = pos;
    item.size = size;
    item.selected = false;
    item.region_norm = ImVec4(0.0f, 0.0f, 1.0f, 1.0f);
    page.items.push_back(item);
}

void composer_apply_template(AppState* app, ComposerPage& page, int tmpl_idx) {
    if (!app) return;
    page.items.clear();
    float w = (float)page.res_w;
    float h = (float)page.res_h;
    switch (tmpl_idx) {
        case 0: {  // Blank
        } break;
        case 1: {  // Field + Legend
            composer_add_item(app, page, COMPOSER_FIELD_VIEW, 0, ImVec2(w * 0.05f, h * 0.1f), ImVec2(w * 0.65f, h * 0.75f));
            composer_add_item(app, page, COMPOSER_LEGEND, 0, ImVec2(w * 0.72f, h * 0.1f), ImVec2(w * 0.22f, h * 0.3f));
        } break;
        case 2: {  // Field + Scope
            composer_add_item(app, page, COMPOSER_FIELD_VIEW, 0, ImVec2(w * 0.05f, h * 0.05f), ImVec2(w * 0.9f, h * 0.6f));
            composer_add_item(app, page, COMPOSER_SCOPE, 0, ImVec2(w * 0.05f, h * 0.68f), ImVec2(w * 0.42f, h * 0.25f));
            composer_add_item(app, page, COMPOSER_FFT, 0, ImVec2(w * 0.53f, h * 0.68f), ImVec2(w * 0.42f, h * 0.25f));
        } break;
        case 3: {  // Field + FFT + Legend
            composer_add_item(app, page, COMPOSER_FIELD_VIEW, 0, ImVec2(w * 0.05f, h * 0.08f), ImVec2(w * 0.65f, h * 0.55f));
            composer_add_item(app, page, COMPOSER_FFT, 0, ImVec2(w * 0.05f, h * 0.66f), ImVec2(w * 0.65f, h * 0.28f));
            composer_add_item(app, page, COMPOSER_LEGEND, 0, ImVec2(w * 0.73f, h * 0.08f), ImVec2(w * 0.22f, h * 0.3f));
        } break;
        default:
            break;
    }
}

static void composer_select_all(ComposerPage& page, bool select) {
    for (auto& it : page.items) it.selected = select;
}

static void composer_align_selected(ComposerPage& page,
                                    int page_w,
                                    int page_h,
                                    const char* mode,
                                    bool snap,
                                    float snap_step) {
    std::vector<ComposerItem*> sel;
    for (auto& it : page.items) {
        if (it.selected) sel.push_back(&it);
    }
    if (sel.empty()) return;

    auto clamp_to_page = [&](ComposerItem* it) {
        if (!it) return;
        if (it->pos.x < 0.0f) it->pos.x = 0.0f;
        if (it->pos.y < 0.0f) it->pos.y = 0.0f;
        if (it->pos.x + it->size.x > page_w) it->pos.x = page_w - it->size.x;
        if (it->pos.y + it->size.y > page_h) it->pos.y = page_h - it->size.y;
    };

    auto snap_pos = [&](ImVec2 v) {
        if (!snap) return v;
        float step = std::max(1.0f, snap_step);
        v.x = std::round(v.x / step) * step;
        v.y = std::round(v.y / step) * step;
        return v;
    };

    if (strcmp(mode, "left") == 0) {
        float min_x = sel[0]->pos.x;
        for (auto* it : sel) min_x = std::min(min_x, it->pos.x);
        for (auto* it : sel) {
            it->pos.x = min_x;
            it->pos = snap_pos(it->pos);
            clamp_to_page(it);
        }
    } else if (strcmp(mode, "right") == 0) {
        float max_r = sel[0]->pos.x + sel[0]->size.x;
        for (auto* it : sel) max_r = std::max(max_r, it->pos.x + it->size.x);
        for (auto* it : sel) {
            it->pos.x = max_r - it->size.x;
            it->pos = snap_pos(it->pos);
            clamp_to_page(it);
        }
    } else if (strcmp(mode, "top") == 0) {
        float min_y = sel[0]->pos.y;
        for (auto* it : sel) min_y = std::min(min_y, it->pos.y);
        for (auto* it : sel) {
            it->pos.y = min_y;
            it->pos = snap_pos(it->pos);
            clamp_to_page(it);
        }
    } else if (strcmp(mode, "bottom") == 0) {
        float max_b = sel[0]->pos.y + sel[0]->size.y;
        for (auto* it : sel) max_b = std::max(max_b, it->pos.y + it->size.y);
        for (auto* it : sel) {
            it->pos.y = max_b - it->size.y;
            it->pos = snap_pos(it->pos);
            clamp_to_page(it);
        }
    } else if (strcmp(mode, "center_x") == 0) {
        float c = 0.0f;
        for (auto* it : sel) c += it->pos.x + it->size.x * 0.5f;
        c /= (float)sel.size();
        for (auto* it : sel) {
            it->pos.x = c - it->size.x * 0.5f;
            it->pos = snap_pos(it->pos);
            clamp_to_page(it);
        }
    } else if (strcmp(mode, "center_y") == 0) {
        float c = 0.0f;
        for (auto* it : sel) c += it->pos.y + it->size.y * 0.5f;
        c /= (float)sel.size();
        for (auto* it : sel) {
            it->pos.y = c - it->size.y * 0.5f;
            it->pos = snap_pos(it->pos);
            clamp_to_page(it);
        }
    } else if (strcmp(mode, "distribute_x") == 0 && sel.size() >= 2) {
        std::sort(sel.begin(), sel.end(), [](const ComposerItem* a, const ComposerItem* b) {
            return a->pos.x < b->pos.x;
        });
        float start = sel.front()->pos.x;
        float end = sel.back()->pos.x + sel.back()->size.x;
        float total_w = 0.0f;
        for (auto* it : sel) total_w += it->size.x;
        float gap = (sel.size() > 1) ? (end - start - total_w) / (float)(sel.size() - 1) : 0.0f;
        float x = start;
        for (auto* it : sel) {
            it->pos.x = x;
            it->pos = snap_pos(it->pos);
            clamp_to_page(it);
            x += it->size.x + gap;
        }
    } else if (strcmp(mode, "distribute_y") == 0 && sel.size() >= 2) {
        std::sort(sel.begin(), sel.end(), [](const ComposerItem* a, const ComposerItem* b) {
            return a->pos.y < b->pos.y;
        });
        float start = sel.front()->pos.y;
        float end = sel.back()->pos.y + sel.back()->size.y;
        float total_h = 0.0f;
        for (auto* it : sel) total_h += it->size.y;
        float gap = (sel.size() > 1) ? (end - start - total_h) / (float)(sel.size() - 1) : 0.0f;
        float y = start;
        for (auto* it : sel) {
            it->pos.y = y;
            it->pos = snap_pos(it->pos);
            clamp_to_page(it);
            y += it->size.y + gap;
        }
    }
}

void ensure_composer_initialized(AppState* app) {
    if (!app) return;
    if (!app->composer_pages.empty()) return;
    app->composer_next_item_id = 1;
    ComposerPage page{};
    std::snprintf(page.name, sizeof(page.name), "Page 1");
    page.res_w = 1280;
    page.res_h = 720;
    page.bg = ImVec4(0.08f, 0.08f, 0.10f, 1.0f);
    page.transparent_bg = false;
        std::snprintf(page.output_name, sizeof(page.output_name), "composer_page_1");
        page.output_format = 0;
        page.fps = 30;
        page.frames = 60;
         page.video_kbps = 4000;
    composer_add_item(app, page, COMPOSER_FIELD_VIEW, 0, ImVec2(80, 80), ImVec2(720, 480));
    composer_add_item(app, page, COMPOSER_LEGEND, 0, ImVec2(840, 80), ImVec2(320, 200));
    app->composer_pages.push_back(page);
    app->composer_active_page = 0;
    std::snprintf(app->composer_status, sizeof(app->composer_status), "Composer ready");
    app->composer_last_export_path[0] = '\0';
    app->composer_preview_tex = nullptr;
    app->composer_preview_tex_size = ImVec2(0, 0);
    app->composer_preview_frames.clear();
    app->composer_preview_frame_idx = 0;
    app->composer_preview_frame_count = 0;
    app->composer_preview_fps = 30.0f;
    app->composer_preview_time = 0.0f;
    app->composer_preview_playing = false;
    app->composer_preview_max_frames = 120;
    app->composer_preview_target_width = 480;
    app->composer_preview_mutate_sim = true;
    app->composer_user_templates.clear();
    app->composer_dragging = false;
    app->composer_drag_item = -1;
    app->composer_drag_offset = ImVec2(0, 0);
    app->composer_resizing = false;
    app->composer_resize_item = -1;
    app->composer_resize_corner = -1;
    app->composer_resize_start_pos = ImVec2(0, 0);
    app->composer_resize_start_size = ImVec2(0, 0);
    app->composer_resize_start_mouse = ImVec2(0, 0);
    app->composer_snap = true;
    app->composer_snap_step = 4.0f;
    app->composer_canvas_grid = false;
    app->composer_canvas_grid_step = 32;
    app->composer_request_export_all = false;
    app->composer_headless_verbose = false;
    app->composer_pick_region_active = false;
    app->composer_pick_region_dragging = false;
    app->composer_pick_region_viewport = 0;
    app->composer_pick_region_page = 0;
    app->composer_pick_region_target_item = -1;
    app->composer_pick_region_start_norm = ImVec2(0.0f, 0.0f);
    app->composer_pick_region_end_norm = ImVec2(1.0f, 1.0f);
    app->composer_request_animation = false;
    app->composer_animation_steps_per_frame = 1;
}

ImU32 composer_item_color(const ComposerItem& item) {
    switch (item.type) {
        case COMPOSER_FIELD_VIEW: return IM_COL32(70, 150, 240, 200);
        case COMPOSER_REGION:     return IM_COL32(160, 120, 240, 200);
        case COMPOSER_SCOPE:      return IM_COL32(120, 200, 120, 200);
        case COMPOSER_FFT:        return IM_COL32(200, 160, 80, 200);
        case COMPOSER_LEGEND:     return IM_COL32(220, 220, 120, 200);
        case COMPOSER_MEAS:       return IM_COL32(240, 120, 120, 200);
        case COMPOSER_SMITH:      return IM_COL32(120, 200, 200, 200);
        default:                  return IM_COL32(200, 200, 200, 180);
    }
}

static bool composer_generate_preview(AppState* app,
                                      RenderContext* render,
                                      SimulationState* sim,
                                      const Scope* scope,
                                      int page_idx) {
    if (!app || !render || !render->renderer || !sim) return false;
    SDL_Surface* frame_surface = render_composer_page_surface(app, render, sim, scope, page_idx, nullptr, nullptr);
    if (!frame_surface) return false;
    SDL_Texture* tex = SDL_CreateTextureFromSurface(render->renderer, frame_surface);
    SDL_FreeSurface(frame_surface);
    if (!tex) return false;
    if (app->composer_preview_tex) {
        SDL_DestroyTexture(app->composer_preview_tex);
    }
    int w = 0, h = 0;
    SDL_QueryTexture(tex, nullptr, nullptr, &w, &h);
    app->composer_preview_tex = tex;
    app->composer_preview_tex_size = ImVec2((float)w, (float)h);
    std::snprintf(app->composer_status, sizeof(app->composer_status), "Preview updated (%dx%d)", w, h);
    return true;
}

/* "Re-pick region" waits only as long as its item is on the page in front; the prompt goes with the waiting. */
static void end_stale_region_pick(AppState* app) {
    if (app->composer_pick_region_active && app->composer_pick_region_target_item >= 0) {
        const std::vector<ComposerItem>& items = app->composer_pages[app->composer_active_page].items;
        const bool there = app->composer_pick_region_page == app->composer_active_page &&
                           std::any_of(items.begin(), items.end(), [&](const ComposerItem& it) {
                               return it.id == app->composer_pick_region_target_item;
                           });
        if (!there) {
            app->composer_pick_region_active = false;
            app->composer_pick_region_dragging = false;
        }
    }
    if (!app->composer_pick_region_active &&
        (std::strcmp(app->composer_status, kPickPrompt) == 0 ||
         std::strncmp(app->composer_status, kRepickPrompt, sizeof(kRepickPrompt) - 1) == 0)) {
        app->composer_status[0] = '\0';
    }
}

void draw_print_composer_contents(AppState* app, SDL_Renderer* renderer, SimulationState* sim, Scope* scope, RenderContext* render_ctx) {
    if (!app) return;
    ensure_composer_initialized(app);
    if (app->composer_pages.empty()) {
        ImGui::TextUnformatted("No pages defined.");
        return;
    }
    if (app->composer_active_page >= (int)app->composer_pages.size()) {
        app->composer_active_page = (int)app->composer_pages.size() - 1;
    }

    ImGui::TextUnformatted("Pages:");
    ImGui::SameLine();
    if (ImGui::SmallButton("+ Add Page")) {
        ComposerPage p{};
        int clone_idx = app->composer_active_page;
        if (clone_idx < 0 || clone_idx >= (int)app->composer_pages.size()) clone_idx = 0;
        const ComposerPage& cur = app->composer_pages[clone_idx];
        std::snprintf(p.name, sizeof(p.name), "Page %zu", app->composer_pages.size() + 1);
        p.res_w = cur.res_w;
        p.res_h = cur.res_h;
        p.bg = cur.bg;
        p.transparent_bg = cur.transparent_bg;
        std::snprintf(p.output_name, sizeof(p.output_name), "composer_page_%zu", app->composer_pages.size() + 1);
        p.output_format = cur.output_format;
        p.fps = cur.fps;
        p.frames = cur.frames;
        p.video_kbps = cur.video_kbps;
        app->composer_pages.push_back(p);
        app->composer_active_page = (int)app->composer_pages.size() - 1;
    }

    ImGui::SameLine();
    if (ImGui::SmallButton("Duplicate")) {
        if (!app->composer_pages.empty() && app->composer_active_page >= 0 && app->composer_active_page < (int)app->composer_pages.size()) {
            ComposerPage dup = app->composer_pages[app->composer_active_page];
            std::snprintf(dup.name, sizeof(dup.name), "Page %zu", app->composer_pages.size() + 1);
            std::snprintf(dup.output_name, sizeof(dup.output_name), "composer_page_%zu", app->composer_pages.size() + 1);
            app->composer_pages.push_back(dup);
            app->composer_active_page = (int)app->composer_pages.size() - 1;
        }
    }
    ImGui::SameLine();
    if (ImGui::SmallButton("Delete")) {
        if (app->composer_pages.size() > 1 &&
            app->composer_active_page >= 0 &&
            app->composer_active_page < (int)app->composer_pages.size()) {
            app->composer_pages.erase(app->composer_pages.begin() + app->composer_active_page);
            // The next page moves into this place, and a duplicate has items with the same numbers
            if (app->composer_pick_region_target_item >= 0) app->composer_pick_region_page = -1;
            if (app->composer_active_page >= (int)app->composer_pages.size()) {
                app->composer_active_page = (int)app->composer_pages.size() - 1;
            }
        }
    }

    static int tmpl_choice = 0;
    const char* tmpl_labels[] = {"Blank", "Field+Legend", "Field+Scope", "Field+FFT+Legend"};
    ImGui::PushItemWidth(180.0f);
    ImGui::Combo("Template", &tmpl_choice, tmpl_labels, IM_ARRAYSIZE(tmpl_labels));
    ImGui::PopItemWidth();
    ImGui::SameLine();
    if (ImGui::SmallButton("Apply Template")) {
        if (app->composer_active_page >= 0 && app->composer_active_page < (int)app->composer_pages.size()) {
            composer_apply_template(app, app->composer_pages[app->composer_active_page], tmpl_choice);
        }
    }
    static char user_tmpl_name[32] = "MyTemplate";
    ImGui::InputText("Template name", user_tmpl_name, IM_ARRAYSIZE(user_tmpl_name));
    ImGui::SameLine();
    if (ImGui::SmallButton("Save Current as Template")) {
        if (app->composer_active_page >= 0 && app->composer_active_page < (int)app->composer_pages.size()) {
            ComposerPage saved = app->composer_pages[app->composer_active_page];
            std::snprintf(saved.name, sizeof(saved.name), "%s", user_tmpl_name[0] ? user_tmpl_name : "UserTemplate");
            app->composer_user_templates.push_back(saved);
            if (app->composer_user_templates.size() > 8) {
                app->composer_user_templates.erase(app->composer_user_templates.begin());
            }
        }
    }
    if (!app->composer_user_templates.empty()) {
        if (ImGui::BeginCombo("User Templates", app->composer_user_templates.front().name)) {
            for (size_t i = 0; i < app->composer_user_templates.size(); ++i) {
                bool selected = false;
                if (ImGui::Selectable(app->composer_user_templates[i].name, &selected)) {
                    if (app->composer_active_page >= 0 && app->composer_active_page < (int)app->composer_pages.size()) {
                        app->composer_pages[app->composer_active_page] = app->composer_user_templates[i];
                    }
                }
            }
            ImGui::EndCombo();
        }
    }

    ImGui::TextUnformatted("Pages:");
    ImGui::BeginChild("PageStrip", ImVec2(0, 110), true, ImGuiWindowFlags_HorizontalScrollbar);
    for (size_t i = 0; i < app->composer_pages.size(); ++i) {
        ImGui::PushID((int)i);
        ImVec2 thumb = ImVec2(140, 80);
        bool sel = (int)i == app->composer_active_page;
        ImGui::PushStyleColor(ImGuiCol_Button, sel ? ImGui::GetStyle().Colors[ImGuiCol_ButtonActive] : ImGui::GetStyle().Colors[ImGuiCol_Button]);
        if (ImGui::Button(app->composer_pages[i].name, thumb)) {
            app->composer_active_page = (int)i;
        }
        ImGui::PopStyleColor();
        ImGui::SameLine();
        ImGui::PopID();
    }
    ImGui::NewLine();
    ImGui::EndChild();

    if (app->composer_active_page < 0) app->composer_active_page = 0;
    ComposerPage& page = app->composer_pages[app->composer_active_page];
    if (app->composer_drag_item >= (int)page.items.size()) {
        app->composer_drag_item = -1;
        app->composer_dragging = false;
    }
    if (app->composer_resize_item >= (int)page.items.size()) {
        app->composer_resize_item = -1;
        app->composer_resizing = false;
        app->composer_resize_corner = -1;
    }

    ImGui::Separator();
    ImGui::TextUnformatted("Sources:");
    if (ImGui::Button("Add Field A")) composer_add_item(app, page, COMPOSER_FIELD_VIEW, 0, ImVec2(80, 80), ImVec2(400, 260));
    ImGui::SameLine();
    if (ImGui::Button("Add Field B")) composer_add_item(app, page, COMPOSER_FIELD_VIEW, 1, ImVec2(520, 80), ImVec2(400, 260));
    ImGui::SameLine();
    if (ImGui::Button("Add Legend")) composer_add_item(app, page, COMPOSER_LEGEND, 0, ImVec2(80, 360), ImVec2(280, 180));
    ImGui::SameLine();
    if (ImGui::Button("Add Scope")) composer_add_item(app, page, COMPOSER_SCOPE, 0, ImVec2(380, 360), ImVec2(420, 220));
    if (ImGui::Button("Add FFT")) composer_add_item(app, page, COMPOSER_FFT, 0, ImVec2(820, 360), ImVec2(420, 220));
    ImGui::SameLine();
    if (ImGui::Button("Add Measurements")) composer_add_item(app, page, COMPOSER_MEAS, 0, ImVec2(840, 80), ImVec2(300, 200));
    ImGui::SameLine();
    if (ImGui::Button("Pick Region")) {
        app->composer_pick_region_active = true;
        app->composer_pick_region_dragging = false;
        app->composer_pick_region_viewport = std::clamp(app->composer_pick_region_viewport, 0, 3);
        app->composer_pick_region_page = app->composer_active_page;
        app->composer_pick_region_target_item = -1;
        std::snprintf(app->composer_status, sizeof(app->composer_status), "%s", kPickPrompt);
    }
    ImGui::SameLine();
    if (ImGui::Button("Add Region")) composer_add_item(app, page, COMPOSER_REGION, 0, ImVec2(120, 140), ImVec2(360, 240));

    ImGui::Separator();
    ImGui::Text("Page %s", page.name);
    ImGui::InputInt("Resolution W", &page.res_w);
    ImGui::InputInt("Resolution H", &page.res_h);
    page.res_w = std::max(page.res_w, 320);
    page.res_h = std::max(page.res_h, 240);
    ImGui::InputText("Output name", page.output_name, IM_ARRAYSIZE(page.output_name));
    const char* fmt_labels[] = {"BMP", "PNG", "MP4", "GIF"};
    ImGui::Combo("Format", &page.output_format, fmt_labels, IM_ARRAYSIZE(fmt_labels));
    bool ffmpeg_ok = has_ffmpeg();
    ImGui::TextDisabled("FFmpeg: %s", ffmpeg_ok ? "found" : "missing (MP4/GIF will fall back to PNG)");
    ImGui::SliderInt("FPS (for video)", &page.fps, 5, 60);
    ImGui::InputInt("Frames (animation)", &page.frames);
    if (page.frames < 1) page.frames = 1;
    if (page.output_format == 2) {
        ImGui::BeginDisabled(!ffmpeg_ok);
        ImGui::SliderInt("Video bitrate (kbps, MP4)", &page.video_kbps, 1000, 50000);
        ImGui::EndDisabled();
        if (page.video_kbps < 1000) page.video_kbps = 1000;
        if (page.video_kbps > 50000) page.video_kbps = 50000;
    }
    ImGui::Checkbox("Transparent BG (PNG/GIF)", &page.transparent_bg);
    ImGui::ColorEdit4("Background", (float*)&page.bg, ImGuiColorEditFlags_NoInputs);
    ImGui::SliderInt("Preview max frames", &app->composer_preview_max_frames, 10, 240);
    ImGui::SliderInt("Preview width (px)", &app->composer_preview_target_width, 240, 800);
    ImGui::Checkbox("Preview mutates sim", &app->composer_preview_mutate_sim);
    ImGui::Checkbox("Snap to grid", &app->composer_snap);
    ImGui::SameLine();
    ImGui::SetNextItemWidth(120.0f);
    ImGui::InputFloat("Step", &app->composer_snap_step, 1.0f, 4.0f, "%.1f");
    if (app->composer_snap_step < 1.0f) app->composer_snap_step = 1.0f;
    ImGui::Checkbox("Canvas grid", &app->composer_canvas_grid);
    ImGui::SameLine();
    ImGui::SetNextItemWidth(120.0f);
    ImGui::InputInt("Grid px", &app->composer_canvas_grid_step);
    if (app->composer_canvas_grid_step < 2) app->composer_canvas_grid_step = 2;
    ImGui::Separator();
    ImGui::InputInt("Anim steps/frame", &app->composer_animation_steps_per_frame);
    if (app->composer_animation_steps_per_frame < 1) app->composer_animation_steps_per_frame = 1;
    ImGui::TextDisabled("Frames: %d @ %d fps -> %.2f sec",
                        page.frames,
                        page.fps,
                        (float)page.frames / (float)page.fps);
    ImGui::Separator();
    int sel_count = 0;
    for (const auto& it : page.items) if (it.selected) sel_count++;
    ImGui::Text("Selected: %d", sel_count);
    ImGui::SameLine();
    if (ImGui::SmallButton("Select All")) composer_select_all(page, true);
    ImGui::SameLine();
    if (ImGui::SmallButton("Clear Sel")) composer_select_all(page, false);
    bool can_align = sel_count >= 1;
    bool can_distribute = sel_count >= 2;
    ImGui::BeginDisabled(!can_align);
    if (ImGui::Button("Align Left")) composer_align_selected(page, page.res_w, page.res_h, "left", app->composer_snap, app->composer_snap_step);
    ImGui::SameLine();
    if (ImGui::Button("Align Right")) composer_align_selected(page, page.res_w, page.res_h, "right", app->composer_snap, app->composer_snap_step);
    ImGui::SameLine();
    if (ImGui::Button("Align Top")) composer_align_selected(page, page.res_w, page.res_h, "top", app->composer_snap, app->composer_snap_step);
    ImGui::SameLine();
    if (ImGui::Button("Align Bottom")) composer_align_selected(page, page.res_w, page.res_h, "bottom", app->composer_snap, app->composer_snap_step);
    if (ImGui::Button("Align Center X")) composer_align_selected(page, page.res_w, page.res_h, "center_x", app->composer_snap, app->composer_snap_step);
    ImGui::SameLine();
    if (ImGui::Button("Align Center Y")) composer_align_selected(page, page.res_w, page.res_h, "center_y", app->composer_snap, app->composer_snap_step);
    ImGui::EndDisabled();
    ImGui::BeginDisabled(!can_distribute);
    if (ImGui::Button("Distribute X")) composer_align_selected(page, page.res_w, page.res_h, "distribute_x", app->composer_snap, app->composer_snap_step);
    ImGui::SameLine();
    if (ImGui::Button("Distribute Y")) composer_align_selected(page, page.res_w, page.res_h, "distribute_y", app->composer_snap, app->composer_snap_step);
    ImGui::EndDisabled();
    if (ImGui::Button("Export Page")) {
        app->composer_request_export = true;
        app->composer_request_page = app->composer_active_page;
        std::snprintf(app->composer_status,
                      sizeof(app->composer_status),
                      "Queued export for %s",
                      page.name);
    }
    ImGui::SameLine();
    if (ImGui::Button("Export All Pages")) {
        app->composer_request_export_all = true;
        std::snprintf(app->composer_status,
                      sizeof(app->composer_status),
                      "Queued export for all pages (%zu)",
                      app->composer_pages.size());
    }
    ImGui::SameLine();
    if (ImGui::Button("Export Static PNG")) {
        int old_fmt = page.output_format;
        page.output_format = 1;  // PNG
        export_composer_page(app, render_ctx, sim, scope, app->composer_active_page);
        page.output_format = old_fmt;
    }
    ImGui::SameLine();
    if (ImGui::Button("Export All Static PNG")) {
        for (size_t pi = 0; pi < app->composer_pages.size(); ++pi) {
            int old_fmt = app->composer_pages[pi].output_format;
            app->composer_pages[pi].output_format = 1;
            export_composer_page(app, render_ctx, sim, scope, (int)pi);
            app->composer_pages[pi].output_format = old_fmt;
        }
        std::snprintf(app->composer_status, sizeof(app->composer_status), "Exported all pages as PNG");
    }
    ImGui::SameLine();
    if (ImGui::Button("Export Animation (ffmpeg/PNG)")) {
        app->composer_request_export_all = false;
        app->composer_request_animation = true;
        app->composer_request_page = app->composer_active_page;
        std::snprintf(app->composer_status,
                      sizeof(app->composer_status),
                      "Queued animation export for %s",
                      page.name);
    }
    ImGui::SameLine();
    if (ImGui::Button("Preview Animation")) {
        clear_composer_preview(app);
        SimulationState* preview_sim = nullptr;
        if (app->composer_preview_mutate_sim) {
            preview_sim = sim;
        } else {
            preview_sim = clone_simulation_state(sim);
            if (!preview_sim) {
                std::snprintf(app->composer_status, sizeof(app->composer_status), "Preview clone failed");
            }
        }
        if (!preview_sim) {
            // no sim to preview
        } else {
        // Build preview frames (small) without file IO
        const int max_preview_frames = std::min(page.frames, app->composer_preview_max_frames);
        int steps_per_frame = std::max(1, app->composer_animation_steps_per_frame);
        float scale_factor = 1.0f;
        int target_w = page.res_w;
        int target_h = page.res_h;
        int preview_max_w = std::max(240, app->composer_preview_target_width);
        if (target_w > preview_max_w) {
            scale_factor = (float)preview_max_w / (float)target_w;
            target_w = preview_max_w;
            target_h = (int)std::lround(page.res_h * scale_factor);
        }
        bool ok_all = true;
        Uint64 t0 = SDL_GetPerformanceCounter();
        for (int i = 0; i < max_preview_frames; ++i) {
            if (i > 0) {
                for (int s = 0; s < steps_per_frame; ++s) {
                    fdtd_step(preview_sim);
                }
            }
            SDL_Surface* frame_surface = render_composer_page_surface(app, render_ctx, preview_sim, scope, app->composer_active_page, nullptr, nullptr);
            if (!frame_surface) { ok_all = false; break; }
            SDL_Surface* scaled = SDL_CreateRGBSurfaceWithFormat(0, target_w, target_h, 32, SDL_PIXELFORMAT_RGBA32);
            if (scaled) {
                SDL_Rect dst = {0, 0, target_w, target_h};
                SDL_BlitScaled(frame_surface, nullptr, scaled, &dst);
            }
            SDL_FreeSurface(frame_surface);
            if (!scaled) { ok_all = false; break; }
            SDL_Texture* tex = SDL_CreateTextureFromSurface(renderer, scaled);
            SDL_FreeSurface(scaled);
            if (!tex) { ok_all = false; break; }
            app->composer_preview_frames.push_back(tex);
        }
        app->composer_preview_frame_count = (int)app->composer_preview_frames.size();
        app->composer_preview_frame_idx = 0;
        app->composer_preview_fps = (float)page.fps;
        app->composer_preview_playing = ok_all && app->composer_preview_frame_count > 0;
        app->composer_preview_time = 0.0f;
        if (app->composer_preview_frame_count > 0) {
            int w = 0, h = 0;
            SDL_QueryTexture(app->composer_preview_frames[0], nullptr, nullptr, &w, &h);
            app->composer_preview_tex_size = ImVec2((float)w, (float)h);
        }
        double dt = 0.0;
        if (SDL_GetPerformanceFrequency() > 0) {
            Uint64 t1 = SDL_GetPerformanceCounter();
            dt = (double)(t1 - t0) / (double)SDL_GetPerformanceFrequency();
        }
        std::snprintf(app->composer_status,
                      sizeof(app->composer_status),
                      ok_all ? "Preview built (%d frames @ %d fps in %.2fs)" : "Preview failed",
                      app->composer_preview_frame_count,
                      page.fps,
                      dt);
        }
        if (!app->composer_preview_mutate_sim && preview_sim && preview_sim != sim) {
            fdtd_free(preview_sim);
        }
    }
    ImGui::SameLine();
    ImGui::TextUnformatted(app->composer_status);
    if (app->composer_last_export_path[0]) {
        if (ImGui::SmallButton("Copy export folder")) {
            SDL_SetClipboardText(app->composer_last_export_path);
        }
    }
    // Preview controls
    if (!app->composer_preview_frames.empty()) {
        ImGui::Separator();
        ImGui::Text("Preview: %d frames @ %.0f fps", app->composer_preview_frame_count, app->composer_preview_fps);
        if (ImGui::Button(app->composer_preview_playing ? "Pause" : "Play")) {
            app->composer_preview_playing = !app->composer_preview_playing;
        }
        ImGui::SameLine();
        if (ImGui::Button("Stop")) {
            app->composer_preview_playing = false;
            app->composer_preview_frame_idx = 0;
            app->composer_preview_time = 0.0f;
        }
        ImGui::SameLine();
        if (ImGui::Button("Clear Preview")) {
            clear_composer_preview(app);
        }
        ImGui::SliderInt("Frame", &app->composer_preview_frame_idx, 0, app->composer_preview_frame_count - 1);
        if (app->composer_preview_playing && app->composer_preview_frame_count > 0) {
            float dt = ImGui::GetIO().DeltaTime;
            app->composer_preview_time += dt;
            float frame_interval = 1.0f / std::max(1.0f, app->composer_preview_fps);
            while (app->composer_preview_time >= frame_interval) {
                app->composer_preview_time -= frame_interval;
                app->composer_preview_frame_idx = (app->composer_preview_frame_idx + 1) % app->composer_preview_frame_count;
            }
        }
        if (app->composer_preview_frame_idx >= 0 && app->composer_preview_frame_idx < app->composer_preview_frame_count) {
            SDL_Texture* tex = app->composer_preview_frames[app->composer_preview_frame_idx];
            if (tex) {
                ImVec2 avail = ImGui::GetContentRegionAvail();
                float scale = 1.0f;
                if (app->composer_preview_tex_size.x > 1.0f && app->composer_preview_tex_size.y > 1.0f) {
                    scale = std::min(avail.x / app->composer_preview_tex_size.x, 240.0f / app->composer_preview_tex_size.y);
                    if (scale > 2.0f) scale = 2.0f;
                    if (scale < 0.1f) scale = 0.1f;
                }
                ImVec2 tex_sz(app->composer_preview_tex_size.x * scale, app->composer_preview_tex_size.y * scale);
                ImGui::Image((ImTextureID)tex, tex_sz);
            }
        }
    }

    ImGui::Separator();
    ImVec2 canvas_size = ImVec2(ImGui::GetContentRegionAvail().x, 480.0f);
    if (canvas_size.x < 200.0f) canvas_size.x = 200.0f;
    if (canvas_size.y < 200.0f) canvas_size.y = 200.0f;
    ImGui::BeginChild("ComposerCanvas", canvas_size, true, ImGuiWindowFlags_NoScrollWithMouse | ImGuiWindowFlags_NoScrollbar);
    ImDrawList* dl = ImGui::GetWindowDrawList();
    ImVec2 canvas_pos = ImGui::GetCursorScreenPos();
    float scale = std::min(canvas_size.x / (float)page.res_w, canvas_size.y / (float)page.res_h);
    ImVec2 page_px(page.res_w * scale, page.res_h * scale);
    ImVec2 page_origin = ImVec2(canvas_pos.x + (canvas_size.x - page_px.x) * 0.5f,
                                canvas_pos.y + (canvas_size.y - page_px.y) * 0.5f);
    ImVec2 page_min = page_origin;
    ImVec2 page_max = ImVec2(page_origin.x + page_px.x, page_origin.y + page_px.y);
    dl->AddRectFilled(page_min, page_max, IM_COL32((int)(page.bg.x * 255), (int)(page.bg.y * 255), (int)(page.bg.z * 255), 255));
    dl->AddRect(page_min, page_max, IM_COL32(255, 255, 255, 200), 4.0f, 0, 2.0f);
    if (app->composer_canvas_grid && app->composer_canvas_grid_step > 1) {
        int step = std::max(4, app->composer_canvas_grid_step);
        float step_px = step * scale;
        for (float x = page_min.x; x <= page_max.x + 1.0f; x += step_px) {
            dl->AddLine(ImVec2(x, page_min.y), ImVec2(x, page_max.y), IM_COL32(255, 255, 255, 40));
        }
        for (float y = page_min.y; y <= page_max.y + 1.0f; y += step_px) {
            dl->AddLine(ImVec2(page_min.x, y), ImVec2(page_max.x, y), IM_COL32(255, 255, 255, 40));
        }
    }

    ImGui::InvisibleButton("canvas_btn", canvas_size, ImGuiButtonFlags_MouseButtonLeft);
    bool canvas_hovered = ImGui::IsItemHovered();
    ImVec2 mouse = ImGui::GetIO().MousePos;
    ImVec2 mouse_page = ImVec2((mouse.x - page_origin.x) / scale, (mouse.y - page_origin.y) / scale);

    if (ImGui::IsWindowFocused(ImGuiFocusedFlags_RootAndChildWindows) &&
        ImGui::IsKeyPressed(ImGuiKey_Delete)) {
        page.items.erase(std::remove_if(page.items.begin(), page.items.end(),
                                        [](const ComposerItem& it) { return it.selected; }),
                         page.items.end());
    }

    for (size_t i = 0; i < page.items.size(); ++i) {
        ComposerItem& it = page.items[i];
        ImVec2 minp = ImVec2(page_origin.x + it.pos.x * scale,
                             page_origin.y + it.pos.y * scale);
        ImVec2 maxp = ImVec2(minp.x + it.size.x * scale,
                             minp.y + it.size.y * scale);
        ImU32 col = composer_item_color(it);
        dl->AddRectFilled(minp, maxp, col);
        dl->AddRect(minp, maxp, IM_COL32(255, 255, 255, it.selected ? 255 : 140), 2.0f, 0, it.selected ? 3.0f : 1.5f);
        char label[64];
        const char* type_name = "Item";
        switch (it.type) {
            case COMPOSER_FIELD_VIEW: type_name = "Field"; break;
            case COMPOSER_REGION: type_name = "Region"; break;
            case COMPOSER_SCOPE: type_name = "Scope"; break;
            case COMPOSER_FFT: type_name = "FFT"; break;
            case COMPOSER_LEGEND: type_name = "Legend"; break;
            case COMPOSER_MEAS: type_name = "Measurements"; break;
            case COMPOSER_SMITH: type_name = "Smith"; break;
        }
        std::snprintf(label, sizeof(label), "%s #%d", type_name, it.id);
        dl->AddText(ImVec2(minp.x + 6, minp.y + 6), IM_COL32(20, 20, 20, 255), label);

        if (it.selected) {
            const float handle_sz = 10.0f;
            ImVec2 corners[4] = {minp,
                                 ImVec2(maxp.x, minp.y),
                                 ImVec2(minp.x, maxp.y),
                                 maxp};
            for (int h = 0; h < 4; ++h) {
                ImVec2 hc = corners[h];
                ImVec2 hmin = ImVec2(hc.x - handle_sz * 0.5f, hc.y - handle_sz * 0.5f);
                ImVec2 hmax = ImVec2(hc.x + handle_sz * 0.5f, hc.y + handle_sz * 0.5f);
                bool hhover = mouse.x >= hmin.x && mouse.x <= hmax.x &&
                              mouse.y >= hmin.y && mouse.y <= hmax.y;
                ImU32 hcol = hhover ? IM_COL32(255, 200, 80, 255) : IM_COL32(240, 240, 240, 230);
                if (hhover) {
                    ImGuiMouseCursor cur = (h == 0 || h == 3) ? ImGuiMouseCursor_ResizeNWSE : ImGuiMouseCursor_ResizeNESW;
                    ImGui::SetMouseCursor(cur);
                    if (ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
                        for (auto& other : page.items) other.selected = false;
                        it.selected = true;
                        app->composer_resizing = true;
                        app->composer_resize_item = (int)i;
                        app->composer_resize_corner = h;
                        app->composer_resize_start_pos = it.pos;
                        app->composer_resize_start_size = it.size;
                        app->composer_resize_start_mouse = mouse_page;
                        app->composer_dragging = false;
                        app->composer_drag_item = -1;
                    }
                }
                dl->AddRectFilled(hmin, hmax, hcol, 2.0f);
                dl->AddRect(hmin, hmax, IM_COL32(30, 30, 30, 230), 2.0f);
            }
        }

        bool hovered = canvas_hovered &&
                       mouse.x >= minp.x && mouse.x <= maxp.x &&
                       mouse.y >= minp.y && mouse.y <= maxp.y;
        if (!app->composer_resizing && hovered && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
            bool ctrl = ImGui::GetIO().KeyCtrl;
            if (!ctrl) {
                for (auto& other : page.items) other.selected = false;
                it.selected = true;
            } else {
                it.selected = !it.selected;
            }
            app->composer_dragging = true;
            app->composer_drag_item = (int)i;
            app->composer_drag_offset = ImVec2(mouse_page.x - it.pos.x, mouse_page.y - it.pos.y);
        }
    }

    if (app->composer_resizing && ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
        if (app->composer_resize_item >= 0 && app->composer_resize_item < (int)page.items.size()) {
            ComposerItem& it = page.items[app->composer_resize_item];
            ImVec2 delta = ImVec2(mouse_page.x - app->composer_resize_start_mouse.x,
                                  mouse_page.y - app->composer_resize_start_mouse.y);
            float left = app->composer_resize_start_pos.x;
            float right = left + app->composer_resize_start_size.x;
            float top = app->composer_resize_start_pos.y;
            float bottom = top + app->composer_resize_start_size.y;
            switch (app->composer_resize_corner) {
                case 0: left += delta.x; top += delta.y; break;
                case 1: right += delta.x; top += delta.y; break;
                case 2: left += delta.x; bottom += delta.y; break;
                case 3: right += delta.x; bottom += delta.y; break;
                default: break;
            }
            const float kMin = 24.0f;
            if (right - left < kMin) {
                if (app->composer_resize_corner == 0 || app->composer_resize_corner == 2) {
                    left = right - kMin;
                } else {
                    right = left + kMin;
                }
            }
            if (bottom - top < kMin) {
                if (app->composer_resize_corner == 0 || app->composer_resize_corner == 1) {
                    top = bottom - kMin;
                } else {
                    bottom = top + kMin;
                }
            }
            if (app->composer_snap) {
                float step = std::max(1.0f, app->composer_snap_step);
                left = std::round(left / step) * step;
                right = std::round(right / step) * step;
                top = std::round(top / step) * step;
                bottom = std::round(bottom / step) * step;
            }
            left = std::max(left, 0.0f);
            top = std::max(top, 0.0f);
            right = std::min(right, (float)page.res_w);
            bottom = std::min(bottom, (float)page.res_h);
            if (right - left < kMin) right = left + kMin;
            if (bottom - top < kMin) bottom = top + kMin;
            it.pos = ImVec2(left, top);
            it.size = ImVec2(right - left, bottom - top);
        }
    } else if (app->composer_resizing && ImGui::IsMouseReleased(ImGuiMouseButton_Left)) {
        app->composer_resizing = false;
        app->composer_resize_item = -1;
        app->composer_resize_corner = -1;
    } else if (app->composer_dragging && ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
        if (app->composer_drag_item >= 0 && app->composer_drag_item < (int)page.items.size()) {
            ComposerItem& drag = page.items[app->composer_drag_item];
            drag.pos = ImVec2(mouse_page.x - app->composer_drag_offset.x,
                              mouse_page.y - app->composer_drag_offset.y);
            if (app->composer_snap) {
                float step = std::max(1.0f, app->composer_snap_step);
                drag.pos.x = std::round(drag.pos.x / step) * step;
                drag.pos.y = std::round(drag.pos.y / step) * step;
            }
            if (drag.pos.x < 0) drag.pos.x = 0;
            if (drag.pos.y < 0) drag.pos.y = 0;
            if (drag.pos.x + drag.size.x > page.res_w) drag.pos.x = page.res_w - drag.size.x;
            if (drag.pos.y + drag.size.y > page.res_h) drag.pos.y = page.res_h - drag.size.y;
        }
    }
    if ((app->composer_dragging && ImGui::IsMouseReleased(ImGuiMouseButton_Left)) ||
        (!ImGui::IsMouseDown(ImGuiMouseButton_Left) && app->composer_dragging)) {
        app->composer_dragging = false;
        app->composer_drag_item = -1;
    }

    ImGui::EndChild();

    ImGui::Separator();
    // Item properties
    ComposerItem* sel = nullptr;
    for (auto& it : page.items) {
        if (it.selected) { sel = &it; break; }
    }
        if (sel) {
            ImGui::Text("Selected: #%d", sel->id);
            ImGui::TextUnformatted("Type:");
            ImGui::SameLine();
            const char* type_name = "Item";
            switch (sel->type) {
                case COMPOSER_FIELD_VIEW: type_name = "Field"; break;
                case COMPOSER_REGION: type_name = "Region"; break;
                case COMPOSER_SCOPE: type_name = "Scope"; break;
                case COMPOSER_FFT: type_name = "FFT"; break;
                case COMPOSER_LEGEND: type_name = "Legend"; break;
                case COMPOSER_MEAS: type_name = "Measurements"; break;
                case COMPOSER_SMITH: type_name = "Smith"; break;
            }
            ImGui::TextUnformatted(type_name);
            ImGui::InputFloat2("Pos", (float*)&sel->pos);
            ImGui::InputFloat2("Size", (float*)&sel->size);
        if (sel->type == COMPOSER_FIELD_VIEW) {
            ImGui::InputInt("Viewport", &sel->viewport_idx);
            if (sel->viewport_idx < 0) sel->viewport_idx = 0;
            if (sel->viewport_idx > 3) sel->viewport_idx = 3;
        } else if (sel->type == COMPOSER_REGION) {
                ImGui::InputInt("Viewport", &sel->viewport_idx);
                if (sel->viewport_idx < 0) sel->viewport_idx = 0;
                if (sel->viewport_idx > 3) sel->viewport_idx = 3;
                float r[4] = {sel->region_norm.x, sel->region_norm.y, sel->region_norm.z, sel->region_norm.w};
                if (ImGui::InputFloat4("Region (x0,y0,x1,y1)", r)) {
                    sel->region_norm = ImVec4(r[0], r[1], r[2], r[3]);
                    if (sel->region_norm.x < 0.0f) sel->region_norm.x = 0.0f;
                    if (sel->region_norm.y < 0.0f) sel->region_norm.y = 0.0f;
                    if (sel->region_norm.z > 1.0f) sel->region_norm.z = 1.0f;
                    if (sel->region_norm.w > 1.0f) sel->region_norm.w = 1.0f;
                    if (sel->region_norm.z < sel->region_norm.x + 0.001f) sel->region_norm.z = sel->region_norm.x + 0.001f;
                    if (sel->region_norm.w < sel->region_norm.y + 0.001f) sel->region_norm.w = sel->region_norm.y + 0.001f;
                }
                if (ImGui::SmallButton("Re-pick region")) {
                    app->composer_pick_region_active = true;
                    app->composer_pick_region_dragging = false;
                    app->composer_pick_region_viewport = sel->viewport_idx;
                    app->composer_pick_region_page = app->composer_active_page;
                    app->composer_pick_region_target_item = sel->id;
                    app->composer_pick_region_start_norm = ImVec2(sel->region_norm.x, sel->region_norm.y);
                    app->composer_pick_region_end_norm = ImVec2(sel->region_norm.z, sel->region_norm.w);
                    std::snprintf(app->composer_status, sizeof(app->composer_status), "%s%d", kRepickPrompt, sel->id);
                }
            }
            if (ImGui::Button("Delete Item")) {
                page.items.erase(std::remove_if(page.items.begin(), page.items.end(),
                                                [&](const ComposerItem& it) { return it.id == sel->id; }),
                                 page.items.end());
            sel = nullptr;
        }
    } else {
        ImGui::TextUnformatted("Select an item to edit properties.");
    }
    end_stale_region_pick(app);
}

static void clear_composer_preview(AppState* app) {
    if (!app) return;
    if (app->composer_preview_tex) {
        SDL_DestroyTexture(app->composer_preview_tex);
        app->composer_preview_tex = nullptr;
    }
    for (SDL_Texture* t : app->composer_preview_frames) {
        if (t) SDL_DestroyTexture(t);
    }
    app->composer_preview_frames.clear();
    app->composer_preview_frame_idx = 0;
    app->composer_preview_frame_count = 0;
    app->composer_preview_playing = false;
    app->composer_preview_time = 0.0f;
    app->composer_preview_tex_size = ImVec2(0, 0);
    app->composer_preview_fps = 30.0f;
}

// Minimal JSON parser for composer layouts (expects array "pages" with fields we use)
bool composer_load_layout_json(AppState* app, const char* path) {
    if (!app || !path) return false;
    std::error_code ec;
    std::string data;
    if (!std::filesystem::exists(path, ec)) return false;
    {
        std::ifstream f(path, std::ios::in | std::ios::binary);
        if (!f) return false;
        std::ostringstream oss;
        oss << f.rdbuf();
        data = oss.str();
    }
    if (data.empty()) return false;
    // Very naive JSON-ish reader for our saved format. This is intentionally permissive:
    // it looks for keys and brackets without needing strict JSON.
    auto read_int = [&](const std::string& key, const std::string& src, size_t from, int defv) -> int {
        std::string pat = "\"" + key + "\"";
        size_t pos = src.find(pat, from);
        if (pos == std::string::npos) return defv;
        pos = src.find(":", pos);
        if (pos == std::string::npos) return defv;
        size_t start = src.find_first_of("-0123456789", pos + 1);
        if (start == std::string::npos) return defv;
        size_t end = src.find_first_not_of("0123456789", start);
        return std::atoi(src.substr(start, end - start).c_str());
    };
    auto read_float = [&](const std::string& key, const std::string& src, size_t from, float defv) -> float {
        std::string pat = "\"" + key + "\"";
        size_t pos = src.find(pat, from);
        if (pos == std::string::npos) return defv;
        pos = src.find(":", pos);
        if (pos == std::string::npos) return defv;
        size_t start = src.find_first_of("-0123456789.", pos + 1);
        if (start == std::string::npos) return defv;
        size_t end = src.find_first_not_of("0123456789.", start);
        return std::atof(src.substr(start, end - start).c_str());
    };
    auto read_string = [&](const std::string& key, const std::string& src, size_t from) -> std::string {
        std::string pat = "\"" + key + "\"";
        size_t pos = src.find(pat, from);
        if (pos == std::string::npos) return std::string();
        pos = src.find(":", pos);
        if (pos == std::string::npos) return std::string();
        size_t start = src.find("\"", pos);
        if (start == std::string::npos) return std::string();
        size_t end = src.find("\"", start + 1);
        if (end == std::string::npos) return std::string();
        return src.substr(start + 1, end - start - 1);
    };
    auto read_vec2 = [&](const std::string& key, const std::string& src, size_t from, ImVec2 defv) -> ImVec2 {
        std::string pat = "\"" + key + "\"";
        size_t pos = src.find(pat, from);
        if (pos == std::string::npos) return defv;
        size_t lb = src.find("[", pos);
        size_t rb = (lb != std::string::npos) ? src.find("]", lb) : std::string::npos;
        if (lb == std::string::npos || rb == std::string::npos) return defv;
        float a = defv.x, b = defv.y;
        std::sscanf(src.substr(lb + 1, rb - lb - 1).c_str(), "%f , %f", &a, &b);
        return ImVec2(a, b);
    };
    auto read_vec4 = [&](const std::string& key, const std::string& src, size_t from, ImVec4 defv) -> ImVec4 {
        std::string pat = "\"" + key + "\"";
        size_t pos = src.find(pat, from);
        if (pos == std::string::npos) return defv;
        size_t lb = src.find("[", pos);
        size_t rb = (lb != std::string::npos) ? src.find("]", lb) : std::string::npos;
        if (lb == std::string::npos || rb == std::string::npos) return defv;
        float a = defv.x, b = defv.y, c = defv.z, d = defv.w;
        std::sscanf(src.substr(lb + 1, rb - lb - 1).c_str(), "%f , %f , %f , %f", &a, &b, &c, &d);
        return ImVec4(a, b, c, d);
    };
    auto read_bool = [&](const std::string& key, const std::string& src, size_t from, bool defv) -> bool {
        return read_int(key, src, from, defv ? 1 : 0) != 0;
    };

    size_t pages_pos = data.find("\"pages\"");
    if (pages_pos == std::string::npos) return false;
    size_t arr_pos = data.find("[", pages_pos);
    if (arr_pos == std::string::npos) return false;

    std::vector<ComposerPage> loaded;
    int max_item_id = 1;
    size_t pos = arr_pos;
    while (true) {
        size_t obj_start = data.find("{", pos);
        if (obj_start == std::string::npos) break;
        int brace = 0;
        size_t obj_end = std::string::npos;
        for (size_t i = obj_start; i < data.size(); ++i) {
            if (data[i] == '{') brace++;
            else if (data[i] == '}') {
                brace--;
                if (brace == 0) {
                    obj_end = i;
                    break;
                }
            }
        }
        if (obj_end == std::string::npos) break;
        std::string obj = data.substr(obj_start, obj_end - obj_start + 1);

        ComposerPage p{};
        std::snprintf(p.name, sizeof(p.name), "Page %zu", loaded.size() + 1);
        std::string pname = read_string("name", obj, 0);
        if (!pname.empty()) std::snprintf(p.name, sizeof(p.name), "%s", pname.c_str());
        p.res_w = read_int("res_w", obj, 0, 1280);
        p.res_h = read_int("res_h", obj, 0, 720);
        std::string oname = read_string("output_name", obj, 0);
        if (!oname.empty()) std::snprintf(p.output_name, sizeof(p.output_name), "%s", oname.c_str());
        p.output_format = read_int("output_format", obj, 0, 0);
        p.fps = read_int("fps", obj, 0, 30);
        p.frames = read_int("frames", obj, 0, 60);
        p.video_kbps = read_int("video_kbps", obj, 0, 4000);
        p.transparent_bg = read_bool("transparent_bg", obj, 0, false);
        ImVec4 bg_from_vec = read_vec4("bg", obj, 0, ImVec4(-1, -1, -1, -1));
        if (bg_from_vec.x >= 0.0f) {
            p.bg = bg_from_vec;
        } else {
            float bgx = read_float("bg_r", obj, 0, 0.08f);
            float bgy = read_float("bg_g", obj, 0, 0.08f);
            float bgz = read_float("bg_b", obj, 0, 0.10f);
            float bga = read_float("bg_a", obj, 0, 1.0f);
            p.bg = ImVec4(bgx, bgy, bgz, bga);
        }

        // Items
        size_t items_pos = obj.find("\"items\"");
        if (items_pos != std::string::npos) {
            size_t arr_start = obj.find("[", items_pos);
            if (arr_start != std::string::npos) {
                size_t arr_end = std::string::npos;
                int arr_depth = 0;
                for (size_t i = arr_start; i < obj.size(); ++i) {
                    if (obj[i] == '[') arr_depth++;
                    else if (obj[i] == ']') {
                        arr_depth--;
                        if (arr_depth == 0) {
                            arr_end = i;
                            break;
                        }
                    }
                }
                size_t cursor = arr_start + 1;
                while (arr_end != std::string::npos && cursor < arr_end) {
                    size_t it_start = obj.find("{", cursor);
                    if (it_start == std::string::npos || it_start > arr_end) break;
                    int it_depth = 0;
                    size_t it_end = std::string::npos;
                    for (size_t i = it_start; i <= arr_end; ++i) {
                        if (obj[i] == '{') it_depth++;
                        else if (obj[i] == '}') {
                            it_depth--;
                            if (it_depth == 0) {
                                it_end = i;
                                break;
                            }
                        }
                    }
                    if (it_end == std::string::npos) break;
                    std::string item_str = obj.substr(it_start, it_end - it_start + 1);
                    ComposerItem it{};
                    it.id = read_int("id", item_str, 0, max_item_id++);
                    max_item_id = std::max(max_item_id, it.id + 1);
                    std::string tname = read_string("type", item_str, 0);
                    if (!tname.empty()) {
                        std::string lower = tname;
                        std::transform(lower.begin(), lower.end(), lower.begin(), [](unsigned char c) { return (char)std::tolower(c); });
                        if (lower.find("field") != std::string::npos) it.type = COMPOSER_FIELD_VIEW;
                        else if (lower.find("legend") != std::string::npos) it.type = COMPOSER_LEGEND;
                        else if (lower.find("scope") != std::string::npos) it.type = COMPOSER_SCOPE;
                        else if (lower.find("fft") != std::string::npos) it.type = COMPOSER_FFT;
                        else if (lower.find("region") != std::string::npos) it.type = COMPOSER_REGION;
                        else if (lower.find("meas") != std::string::npos) it.type = COMPOSER_MEAS;
                        else if (lower.find("smith") != std::string::npos) it.type = COMPOSER_SMITH;
                    } else {
                        it.type = (ComposerItemType)read_int("type", item_str, 0, (int)COMPOSER_FIELD_VIEW);
                    }
                    if (it.type < COMPOSER_FIELD_VIEW || it.type > COMPOSER_SMITH) {
                        it.type = COMPOSER_FIELD_VIEW;
                    }
                    it.viewport_idx = read_int("viewport_idx", item_str, 0, 0);
                    it.viewport_idx = read_int("viewport", item_str, 0, it.viewport_idx);
                    it.viewport_idx = read_int("vp", item_str, 0, it.viewport_idx);
                    it.pos = read_vec2("pos", item_str, 0, ImVec2(80, 80));
                    it.size = read_vec2("size", item_str, 0, ImVec2(320, 240));
                    if (it.size.x <= 0.0f) it.size.x = read_float("w", item_str, 0, 320.0f);
                    if (it.size.y <= 0.0f) it.size.y = read_float("h", item_str, 0, 240.0f);
                    ImVec4 reg = read_vec4("region", item_str, 0, ImVec4(0, 0, 1, 1));
                    ImVec4 reg_norm = read_vec4("region_norm", item_str, 0, reg);
                    it.region_norm = reg_norm;
                    it.selected = false;
                    p.items.push_back(it);
                    cursor = it_end + 1;
                }
            }
        }

        loaded.push_back(p);
        pos = obj_end + 1;
        size_t next_obj = data.find("{", pos);
        size_t closing = data.find("]", pos);
        if (closing != std::string::npos && (next_obj == std::string::npos || closing < next_obj)) break;
    }
    if (!loaded.empty()) {
        app->composer_pages = loaded;
        app->composer_active_page = 0;
        app->composer_next_item_id = max_item_id;
        return true;
    }
    return false;
}
