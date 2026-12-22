#include "viewport.h"

#include "fdtd_core.h"
#include "core/material_library.h"
#include "ui_render.h"
#include "imgui_internal.h"

#include <algorithm>
#include <cmath>

double clamp01(double v) {
    if (v < 0.0) return 0.0;
    if (v > 1.0) return 1.0;
    return v;
}

int normalized_to_cell_index(double frac, int n) {
    if (n <= 0) return 0;
    double clamped = clamp01(frac);
    int idx = (int)std::lround(clamped * (double)(n - 1));
    const int pad = 2;
    if (idx < pad) idx = pad;
    if (idx >= n - pad && n > pad) idx = n - pad - 1;
    if (idx < 0) idx = 0;
    if (idx >= n) idx = n - 1;
    return idx;
}

static ImVec2 compute_center_offset(const ViewportInstance& vp,
                                    const SimulationState* sim,
                                    int scale) {
    ImVec2 offset(0.0f, 0.0f);
    if (!sim || scale <= 0) return offset;
    float field_px_w = (float)(sim->nx * scale);
    float field_px_h = (float)(sim->ny * scale);
    if (vp.size.x > field_px_w) {
        offset.x = (vp.size.x - field_px_w) * 0.5f;
    }
    if (vp.size.y > field_px_h) {
        offset.y = (vp.size.y - field_px_h) * 0.5f;
    }
    return offset;
}

ImVec2 compute_viewport_offset(const ViewportInstance& vp,
                               const SimulationState* sim,
                               int scale) {
    ImVec2 centered = compute_center_offset(vp, sim, scale);
    return ImVec2(vp.pan_x + centered.x, vp.pan_y + centered.y);
}

int compute_grid_step_from_scale(int scale) {
    if (scale < 2) return 10;
    if (scale < 8) return 5;
    return 1;
}

void compute_viewport_layout(AppState* app,
                             ImVec2 container_size) {
    if (!app) return;
    const float gap = 4.0f;
    const float min_dim = 200.0f;
    for (int i = 0; i < 4; ++i) {
        app->viewports[i].valid = false;
        app->viewports[i].active = false;
        app->viewports[i].pos = ImVec2(0.0f, 0.0f);
        app->viewports[i].size = ImVec2(0.0f, 0.0f);
    }

    switch (app->viewport_layout) {
        case VIEWPORT_SINGLE: {
            app->viewports[0].pos = ImVec2(0.0f, 0.0f);
            app->viewports[0].size = container_size;
            app->viewports[0].valid = (container_size.x > 4.0f && container_size.y > 4.0f);
        } break;
        case VIEWPORT_HORIZONTAL: {
            float h = (container_size.y - gap) * 0.5f;
            if (h < min_dim) {
                app->viewport_layout = VIEWPORT_SINGLE;
                compute_viewport_layout(app, container_size);
                return;
            }
            app->viewports[0].pos = ImVec2(0.0f, 0.0f);
            app->viewports[0].size = ImVec2(container_size.x, h);
            app->viewports[0].valid = true;
            app->viewports[1].pos = ImVec2(0.0f, h + gap);
            app->viewports[1].size = ImVec2(container_size.x, h);
            app->viewports[1].valid = true;
        } break;
        case VIEWPORT_VERTICAL: {
            float w = (container_size.x - gap) * 0.5f;
            if (w < min_dim) {
                app->viewport_layout = VIEWPORT_SINGLE;
                compute_viewport_layout(app, container_size);
                return;
            }
            app->viewports[0].pos = ImVec2(0.0f, 0.0f);
            app->viewports[0].size = ImVec2(w, container_size.y);
            app->viewports[0].valid = true;
            app->viewports[1].pos = ImVec2(w + gap, 0.0f);
            app->viewports[1].size = ImVec2(w, container_size.y);
            app->viewports[1].valid = true;
        } break;
        case VIEWPORT_QUAD: {
            float w = (container_size.x - gap) * 0.5f;
            float h = (container_size.y - gap) * 0.5f;
            if (w < min_dim || h < min_dim) {
                app->viewport_layout = VIEWPORT_SINGLE;
                compute_viewport_layout(app, container_size);
                return;
            }
            app->viewports[0].pos = ImVec2(0.0f, 0.0f);
            app->viewports[0].size = ImVec2(w, h);
            app->viewports[0].valid = true;
            app->viewports[1].pos = ImVec2(w + gap, 0.0f);
            app->viewports[1].size = ImVec2(w, h);
            app->viewports[1].valid = true;
            app->viewports[2].pos = ImVec2(0.0f, h + gap);
            app->viewports[2].size = ImVec2(w, h);
            app->viewports[2].valid = true;
            app->viewports[3].pos = ImVec2(w + gap, h + gap);
            app->viewports[3].size = ImVec2(w, h);
            app->viewports[3].valid = true;
        } break;
        default:
            break;
    }
}

int get_viewport_at_mouse(const AppState& app, int mx, int my) {
    float local_x = (float)mx - app.viewport_pos.x;
    float local_y = (float)my - app.viewport_pos.y;
    for (int i = 0; i < 4; ++i) {
        const ViewportInstance& vp = app.viewports[i];
        if (!vp.valid) continue;
        if (local_x >= vp.pos.x && local_x < vp.pos.x + vp.size.x &&
            local_y >= vp.pos.y && local_y < vp.pos.y + vp.size.y) {
            return i;
        }
    }
    return -1;
}

void clamp_pan_offset(ViewportInstance* vp,
                      const SimulationState* sim,
                      int scale) {
    if (!vp || !sim || scale <= 0) return;
    ImVec2 center_offset = compute_center_offset(*vp, sim, scale);
    float field_w = (float)(sim->nx * scale);
    float field_h = (float)(sim->ny * scale);
    float viewport_w = vp->size.x;
    float viewport_h = vp->size.y;

    float min_pan_x = -(field_w * 0.9f);
    float max_pan_x = viewport_w * 0.9f;
    float min_pan_y = -(field_h * 0.9f);
    float max_pan_y = viewport_h * 0.9f;

    float effective_pan_x = vp->pan_x + center_offset.x;
    float effective_pan_y = vp->pan_y + center_offset.y;

    effective_pan_x = std::clamp(effective_pan_x, min_pan_x, max_pan_x);
    effective_pan_y = std::clamp(effective_pan_y, min_pan_y, max_pan_y);

    vp->pan_x = std::round(effective_pan_x - center_offset.x);
    vp->pan_y = std::round(effective_pan_y - center_offset.y);
}

void apply_zoom_at_point(ViewportInstance* vp,
                         RenderContext* render,
                         const SimulationState* sim,
                         int* scale,
                         float focus_x,
                         float focus_y,
                         float zoom_multiplier,
                         bool smooth) {
    if (!vp || !render || !sim || !scale) return;
    if (*scale <= 0) return;

    ImVec2 center_before = compute_center_offset(*vp, sim, *scale);
    float field_x = focus_x - (vp->pan_x + center_before.x);
    float field_y = focus_y - (vp->pan_y + center_before.y);
    float grid_x = field_x / (float)(*scale);
    float grid_y = field_y / (float)(*scale);

    const float target_zoom = std::clamp(vp->zoom * zoom_multiplier, 0.5f, 32.0f);
    float new_zoom = target_zoom;
    if (smooth) {
        const float zoom_alpha = 0.25f;  // ease wheel only; buttons stay snappy
        new_zoom = ImLerp(vp->zoom, target_zoom, zoom_alpha);
    }
    vp->zoom = new_zoom;

    *scale = (int)std::lround(new_zoom);
    if (*scale < 1) *scale = 1;
    render->scale = *scale;

    ImVec2 center_after = compute_center_offset(*vp, sim, *scale);
    float effective_pan_x = focus_x - grid_x * (float)(*scale);
    float effective_pan_y = focus_y - grid_y * (float)(*scale);
    vp->pan_x = effective_pan_x - center_after.x;
    vp->pan_y = effective_pan_y - center_after.y;

    clamp_pan_offset(vp, sim, *scale);
}

void reset_view_transform(ViewportInstance* vp,
                          RenderContext* render,
                          const SimulationState* sim,
                          int* scale,
                          float default_zoom) {
    if (!vp || !render || !sim || !scale) return;
    vp->zoom = default_zoom;
    *scale = (int)std::lround(default_zoom);
    if (*scale < 1) *scale = 1;
    render->scale = *scale;
    vp->pan_x = 0.0f;
    vp->pan_y = 0.0f;
}

static void render_grid_overlay(RenderContext* render, const SimulationState* sim, SDL_Color color, int grid_step) {
    if (!render || !sim) return;
    SDL_Renderer* rr = render->renderer;
    if (!rr) return;
    if (grid_step < 1) grid_step = 1;
    int width = sim->nx * render->scale;
    int height = sim->ny * render->scale;
    int offset_x = (int)std::lround(render->offset_x);
    int offset_y = (int)std::lround(render->offset_y);
    SDL_SetRenderDrawColor(rr, color.r, color.g, color.b, color.a);
    for (int i = 0; i <= sim->nx; i += grid_step) {
        int x = i * render->scale + offset_x;
        SDL_RenderDrawLine(rr, x, offset_y, x, height + offset_y);
    }
    for (int j = 0; j <= sim->ny; j += grid_step) {
        int y = j * render->scale + offset_y;
        SDL_RenderDrawLine(rr, offset_x, y, width + offset_x, y);
    }
}

static SDL_Color material_color_from_epsilon(double eps) {
    SDL_Color color{128, 128, 128, 255};
    if (eps < 1.05) {
        color = SDL_Color{200, 220, 255, 255};
        return color;
    }
    if (eps > 100.0) {
        color = SDL_Color{184, 115, 51, 255};
        return color;
    }
    const Material* best = NULL;
    double best_diff = 1e9;
    int count = material_library_get_count();
    for (int i = 0; i < count; ++i) {
        const Material* mat = material_library_get_by_index(i);
        if (!mat) continue;
        if (mat->type == MAT_TYPE_PEC || mat->type == MAT_TYPE_PMC) continue;
        double diff = std::fabs(mat->epsilon_r - eps);
        if (diff < best_diff) {
            best_diff = diff;
            best = mat;
        }
    }
    if (best && best_diff < 0.75) {
        color = SDL_Color{best->color_r, best->color_g, best->color_b, 255};
    }
    return color;
}

static void render_material_distribution(RenderContext* render,
                                         const SimulationState* sim,
                                         int scale) {
    if (!render || !render->renderer || !sim || scale <= 0) return;
    int offset_x = (int)std::lround(render->offset_x);
    int offset_y = (int)std::lround(render->offset_y);
    for (int j = 0; j < sim->ny; ++j) {
        for (int i = 0; i < sim->nx; ++i) {
            double eps = fdtd_epsilon_at(sim, i, j);
            SDL_Color color = material_color_from_epsilon(eps);
            SDL_Rect rect = {i * scale + offset_x, j * scale + offset_y, scale, scale};
            SDL_SetRenderDrawColor(render->renderer, color.r, color.g, color.b, color.a);
            SDL_RenderFillRect(render->renderer, &rect);
        }
    }
}

static void render_material_overlay(RenderContext* render,
                                    const SimulationState* sim,
                                    int scale,
                                    float alpha) {
    if (!render || !render->renderer || !sim || scale <= 0) return;
    if (alpha <= 0.0f) return;
    int offset_x = (int)std::lround(render->offset_x);
    int offset_y = (int)std::lround(render->offset_y);
    Uint8 a = (Uint8)(std::fmin(std::fmax(alpha, 0.0f), 1.0f) * 255.0f);
    for (int j = 0; j < sim->ny; ++j) {
        for (int i = 0; i < sim->nx; ++i) {
            double eps = fdtd_epsilon_at(sim, i, j);
            SDL_Color base = material_color_from_epsilon(eps);
            SDL_Rect rect = {i * scale + offset_x, j * scale + offset_y, scale, scale};
            SDL_SetRenderDrawColor(render->renderer, base.r, base.g, base.b, a);
            SDL_RenderFillRect(render->renderer, &rect);
        }
    }
}

void render_material_outlines(RenderContext* render,
                              const SimulationState* sim,
                              int scale) {
    if (!render || !render->renderer || !sim || scale <= 0) return;
    int offset_x = (int)std::lround(render->offset_x);
    int offset_y = (int)std::lround(render->offset_y);
    SDL_SetRenderDrawColor(render->renderer, 255, 255, 255, 160);
    for (int j = 0; j < sim->ny - 1; ++j) {
        for (int i = 0; i < sim->nx - 1; ++i) {
            double eps_here = fdtd_epsilon_at(sim, i, j);
            double eps_right = fdtd_epsilon_at(sim, i + 1, j);
            double eps_down = fdtd_epsilon_at(sim, i, j + 1);
            if (std::fabs(eps_here - eps_right) > 0.1) {
                int x = (i + 1) * scale + offset_x;
                int y0 = j * scale + offset_y;
                int y1 = (j + 1) * scale + offset_y;
                SDL_RenderDrawLine(render->renderer, x, y0, x, y1);
            }
            if (std::fabs(eps_here - eps_down) > 0.1) {
                int x0 = i * scale + offset_x;
                int x1 = (i + 1) * scale + offset_x;
                int y = (j + 1) * scale + offset_y;
                SDL_RenderDrawLine(render->renderer, x0, y, x1, y);
            }
        }
    }
}

ViewportInstance* ensure_active_viewport(AppState* app) {
    if (app->active_viewport_idx >= 0 &&
        app->active_viewport_idx < 4 &&
        app->viewports[app->active_viewport_idx].valid) {
        return &app->viewports[app->active_viewport_idx];
    }
    for (int i = 0; i < 4; ++i) {
        if (app->viewports[i].valid) {
            app->active_viewport_idx = i;
            return &app->viewports[i];
        }
    }
    return nullptr;
}

bool over_viewport_toolbar(const AppState& app, int mx, int my) {
    if (!app.toolbar_valid) return false;
    float x0 = app.toolbar_screen_min.x;
    float y0 = app.toolbar_screen_min.y;
    return (float)mx >= x0 && (float)mx <= x0 + app.toolbar_screen_size.x &&
           (float)my >= y0 && (float)my <= y0 + app.toolbar_screen_size.y;
}

void sync_zoom_from(AppState* app, const ViewportInstance& vp) {
    if (!app->sync_zoom) return;
    for (int i = 0; i < 4; ++i) {
        if (app->viewports[i].valid) app->viewports[i].zoom = vp.zoom;
    }
}

void sync_pan_from(AppState* app, const ViewportInstance& vp) {
    if (!app->sync_pan) return;
    for (int i = 0; i < 4; ++i) {
        if (!app->viewports[i].valid) continue;
        app->viewports[i].pan_x = vp.pan_x;
        app->viewports[i].pan_y = vp.pan_y;
    }
}

void show_zoom_hud(AppState* app, float zoom) {
    app->hud_zoom_value = zoom;
    app->hud_zoom_timer = 1.0f;
}

void show_pan_hud(AppState* app, const ViewportInstance& vp) {
    app->hud_pan_value = ImVec2(vp.pan_x, vp.pan_y);
    app->hud_pan_timer = 1.0f;
}

void update_split_layout(UiSession& ui) {
    AppState& app = ui.app;
    compute_viewport_layout(&app, app.viewport_size);
    bool layout_switched = (app.viewport_layout != ui.last_layout);
    if (layout_switched && app.viewport_layout == VIEWPORT_QUAD) {
        const ViewportViz quad_defaults[4] = {
            VIEWPORT_VIZ_EZ,     // A
            VIEWPORT_VIZ_HX,     // B
            VIEWPORT_VIZ_HY,     // C
            VIEWPORT_VIZ_S_MAG    // D
        };
        for (int i = 0; i < 4; ++i) {
            if (app.viewports[i].valid) {
                app.viewports[i].viz_mode = quad_defaults[i];
            }
        }
        app.active_viewport_idx = 0;
    }
    ui.last_layout = app.viewport_layout;
}

static void render_viewport_vectors(RenderContext* render, const SimulationState* sim, const ViewportInstance& vp, ImVec2 vp_offset, int vp_scale) {
    bool use_h = (vp.viz_mode == VIEWPORT_VIZ_HX ||
                  vp.viz_mode == VIEWPORT_VIZ_HY ||
                  vp.viz_mode == VIEWPORT_VIZ_HMAG);
    bool use_s = (vp.viz_mode == VIEWPORT_VIZ_SX ||
                  vp.viz_mode == VIEWPORT_VIZ_SY ||
                  vp.viz_mode == VIEWPORT_VIZ_S_MAG);
    if (use_h || use_s) {
        SDL_SetRenderDrawColor(render->renderer, 80, 220, 255, 180);
        int stride = (int)std::max(4.0f, 24.0f / (float)vp_scale);
        float arrow_scale = std::min(18.0f, (float)vp_scale * 3.0f);
        for (int i = 0; i < sim->nx; i += stride) {
            for (int j = 0; j < sim->ny; j += stride) {
                float vx = 0.0f, vy = 0.0f;
                if (use_h) {
                    vx = (float)sim->Hy[i][j];
                    vy = -(float)sim->Hx[i][j];
                } else if (use_s) {
                    vx = (float)(sim->Ez[i][j] * sim->Hy[i][j]);
                    vy = (float)(-sim->Ez[i][j] * sim->Hx[i][j]);
                }
                float mag = std::sqrt(vx * vx + vy * vy);
                if (mag < 1e-6f) continue;
                vx /= mag;
                vy /= mag;
                float len = arrow_scale;
                float cx = vp_offset.x + ((float)i + 0.5f) * (float)vp_scale;
                float cy = vp_offset.y + ((float)j + 0.5f) * (float)vp_scale;
                SDL_RenderDrawLine(render->renderer,
                                   (int)cx,
                                   (int)cy,
                                   (int)(cx + vx * len),
                                   (int)(cy + vy * len));
            }
        }
    }
}

static void render_viewport_pane(UiSession& ui, ViewportInstance& vp) {
    AppState& app = ui.app;
    SimulationState* sim = ui.sim;
    RenderContext* render = ui.render;
    SDL_Rect vp_rect = {(int)vp.pos.x, (int)vp.pos.y, (int)vp.size.x, (int)vp.size.y};
    SDL_RenderSetViewport(render->renderer, &vp_rect);

    int vp_scale = (int)std::lround(vp.zoom);
    if (vp_scale < 1) vp_scale = 1;
    render->scale = vp_scale;
    ImVec2 vp_offset = compute_viewport_offset(vp, sim, vp_scale);
    render->offset_x = vp_offset.x;
    render->offset_y = vp_offset.y;

    double vmax = viz_has_own_scale(vp.viz_mode) ? ui.viz_vmax[vp.viz_mode] : ui.vmax_smooth;
    if (vmax <= 0.0) vmax = 1.0;

    bool channel_na = false;
    switch (vp.viz_mode) {
        case VIEWPORT_VIZ_EZ:
            render_field_channel_heatmap(render, sim, FIELD_CH_EZ, vmax, 1.0, &channel_na);
            break;
        case VIEWPORT_VIZ_EZ_ABS:
            render_field_channel_heatmap(render, sim, FIELD_CH_EZ_ABS, vmax, 1.0, &channel_na);
            break;
        case VIEWPORT_VIZ_HX:
            render_field_channel_heatmap(render, sim, FIELD_CH_HX, vmax, 1.0, &channel_na);
            break;
        case VIEWPORT_VIZ_HY:
            render_field_channel_heatmap(render, sim, FIELD_CH_HY, vmax, 1.0, &channel_na);
            break;
        case VIEWPORT_VIZ_HMAG:
            render_field_channel_heatmap(render, sim, FIELD_CH_H_MAG, vmax, 1.0, &channel_na);
            break;
        case VIEWPORT_VIZ_SX:
            render_field_channel_heatmap(render, sim, FIELD_CH_SX, vmax, 1.0, &channel_na);
            break;
        case VIEWPORT_VIZ_SY:
            render_field_channel_heatmap(render, sim, FIELD_CH_SY, vmax, 1.0, &channel_na);
            break;
        case VIEWPORT_VIZ_S_MAG:
            render_field_channel_heatmap(render, sim, FIELD_CH_S_MAG, vmax, 1.0, &channel_na);
            break;
        case VIEWPORT_VIZ_EX:
            render_field_channel_heatmap(render, sim, FIELD_CH_EX, vmax, 1.0, &channel_na);
            break;
        case VIEWPORT_VIZ_EY:
            render_field_channel_heatmap(render, sim, FIELD_CH_EY, vmax, 1.0, &channel_na);
            break;
        case VIEWPORT_VIZ_HZ:
            render_field_channel_heatmap(render, sim, FIELD_CH_HZ, vmax, 1.0, &channel_na);
            break;
        case VIEWPORT_VIZ_MATERIAL:
            render_material_distribution(render, sim, vp_scale);
            break;
        case VIEWPORT_VIZ_OVERLAY:
            render_field_channel_heatmap(render, sim, FIELD_CH_EZ, vmax, 1.0, &channel_na);
            SDL_SetRenderDrawBlendMode(render->renderer, SDL_BLENDMODE_BLEND);
            render_material_overlay(render,
                                    sim,
                                    vp_scale,
                                    app.material_overlay_alpha);
            SDL_SetRenderDrawBlendMode(render->renderer, SDL_BLENDMODE_NONE);
            break;
        default:
            render_field_channel_heatmap(render, sim, FIELD_CH_EZ, vmax, 1.0, &channel_na);
            break;
    }

    if (app.show_material_outlines) {
        SDL_SetRenderDrawBlendMode(render->renderer, SDL_BLENDMODE_BLEND);
        render_material_outlines(render, sim, vp_scale);
        SDL_SetRenderDrawBlendMode(render->renderer, SDL_BLENDMODE_NONE);
    }

    if (vp.show_grid) {
        SDL_Color grid_col = {40, 40, 50, 255};
        int grid_step = compute_grid_step_from_scale(vp_scale);
        render_grid_overlay(render, sim, grid_col, grid_step);
    }
    if (vp.show_sources) {
        render_sources(render, sim->sources);
    }
    if (vp.show_vectors) {
        render_viewport_vectors(render, sim, vp, vp_offset, vp_scale);
    }
}

void render_viewport_texture(UiSession& ui) {
    AppState& app = ui.app;
    RenderContext* render = ui.render;
    ui.viewport_texture = nullptr;
    if (!app.viewport_valid) return;
    int tex_w = (int)app.viewport_size.x;
    int tex_h = (int)app.viewport_size.y;
    if (tex_w < 1) tex_w = 1;
    if (tex_h < 1) tex_h = 1;
    if (!ui.field_texture || tex_w != ui.field_tex_w || tex_h != ui.field_tex_h) {
        if (ui.field_texture) {
            SDL_DestroyTexture(ui.field_texture);
        }
        ui.field_texture =
            SDL_CreateTexture(render->renderer,
                              SDL_PIXELFORMAT_RGBA8888,
                              SDL_TEXTUREACCESS_TARGET,
                              tex_w,
                              tex_h);
        ui.field_tex_w = tex_w;
        ui.field_tex_h = tex_h;
    }
    ui.viewport_texture = ui.field_texture;
    SDL_SetRenderTarget(render->renderer, ui.viewport_texture);
    SDL_SetRenderDrawColor(render->renderer,
                           ui.viewport_clear_color.r,
                           ui.viewport_clear_color.g,
                           ui.viewport_clear_color.b,
                           ui.viewport_clear_color.a);
    SDL_RenderClear(render->renderer);

    for (int vp_idx = 0; vp_idx < 4; ++vp_idx) {
        if (app.viewports[vp_idx].valid) render_viewport_pane(ui, app.viewports[vp_idx]);
    }
    render->offset_x = 0.0f;
    render->offset_y = 0.0f;
    SDL_RenderSetViewport(render->renderer, NULL);
    SDL_SetRenderTarget(render->renderer, NULL);
}
