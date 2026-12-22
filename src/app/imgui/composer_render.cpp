#include "composer_render.h"

#include "composer.h"
#include "scope_panel.h"
#include "viewport.h"

#include "ui_render.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

static SDL_Color composer_viewport_clear(const AppState* app) {
    int preset = app ? app->theme_preset : 0;
    switch (preset) {
        case 2:  // THEME_PRESET_LIGHT
            return SDL_Color{235, 236, 240, 255};
        case 3:  // THEME_PRESET_HIGH_CONTRAST
            return SDL_Color{4, 4, 4, 255};
        default:  // Dark/Blender
            return SDL_Color{8, 8, 10, 255};
    }
}

static void composer_theme(SDL_Color* bg, SDL_Color* border, SDL_Color* accent) {
    if (bg) *bg = SDL_Color{22, 24, 34, 255};
    if (border) *border = SDL_Color{70, 74, 96, 255};
    if (accent) *accent = SDL_Color{0, 220, 120, 255};
}

static SDL_Surface* composer_render_field_surface(AppState* app,
                                                  RenderContext* render,
                                                  const SimulationState* sim,
                                                  const ViewportInstance& vp_src,
                                                  int target_w,
                                                  int target_h,
                                                  bool use_region,
                                                  ImVec4 region_norm) {
    if (!render || !render->renderer || !sim) return nullptr;
    if (target_w <= 1 || target_h <= 1) return nullptr;

    SDL_Renderer* rr = render->renderer;
    SDL_Texture* tex = SDL_CreateTexture(rr,
                                         SDL_PIXELFORMAT_RGBA8888,
                                         SDL_TEXTUREACCESS_TARGET,
                                         target_w,
                                         target_h);
    if (!tex) return nullptr;

    SDL_Texture* prev_target = SDL_GetRenderTarget(rr);
    SDL_Rect prev_viewport;
    SDL_RenderGetViewport(rr, &prev_viewport);
    int prev_scale = render->scale;
    float prev_off_x = render->offset_x;
    float prev_off_y = render->offset_y;
    SDL_BlendMode prev_blend = SDL_BLENDMODE_NONE;
    SDL_GetRenderDrawBlendMode(rr, &prev_blend);

    SDL_Color clear = composer_viewport_clear(app);
    SDL_SetRenderTarget(rr, tex);
    SDL_SetRenderDrawBlendMode(rr, SDL_BLENDMODE_BLEND);
    SDL_SetRenderDrawColor(rr, clear.r, clear.g, clear.b, clear.a);
    SDL_RenderClear(rr);

    SDL_Rect full = {0, 0, target_w, target_h};
    SDL_RenderSetViewport(rr, &full);

    ViewportInstance vp = vp_src;
    vp.size = ImVec2((float)target_w, (float)target_h);
    int vp_scale = (int)std::lround(vp.zoom);
    if (vp_scale < 1) vp_scale = 1;
    ImVec2 vp_offset(0.0f, 0.0f);

    if (use_region) {
        float nx = (float)sim->nx;
        float ny = (float)sim->ny;
        float rx0 = std::clamp(region_norm.x, 0.0f, 1.0f);
        float ry0 = std::clamp(region_norm.y, 0.0f, 1.0f);
        float rx1 = std::clamp(region_norm.z, 0.0f, 1.0f);
        float ry1 = std::clamp(region_norm.w, 0.0f, 1.0f);
        if (rx1 < rx0 + 0.001f) rx1 = rx0 + 0.001f;
        if (ry1 < ry0 + 0.001f) ry1 = ry0 + 0.001f;
        float reg_w_cells = (rx1 - rx0) * nx;
        float reg_h_cells = (ry1 - ry0) * ny;
        float scale_x = (float)target_w / std::max(1.0f, reg_w_cells);
        float scale_y = (float)target_h / std::max(1.0f, reg_h_cells);
        float scale_f = std::min(scale_x, scale_y);
        vp_scale = (int)std::lround(scale_f);
        if (vp_scale < 1) vp_scale = 1;
        render->scale = vp_scale;
        float region_px_w = reg_w_cells * (float)vp_scale;
        float region_px_h = reg_h_cells * (float)vp_scale;
        float center_x = ((float)target_w - region_px_w) * 0.5f;
        float center_y = ((float)target_h - region_px_h) * 0.5f;
        vp_offset.x = center_x - rx0 * nx * (float)vp_scale;
        vp_offset.y = center_y - ry0 * ny * (float)vp_scale;
        render->offset_x = vp_offset.x;
        render->offset_y = vp_offset.y;
    } else {
        render->scale = vp_scale;
        vp_offset = compute_viewport_offset(vp, sim, vp_scale);
        render->offset_x = vp_offset.x;
        render->offset_y = vp_offset.y;
    }

    // A Material view is drawn as Ez here, so it takes the scale of Ez too
    const ViewportViz scale_view = viz_has_scale(vp.viz_mode) ? viz_scale_view(vp.viz_mode) : VIEWPORT_VIZ_EZ;
    double vmax = render_field_channel_size(sim, (FieldChannel)scale_view);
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
            // Skip material-only view for exports to avoid block overlays bleeding
            render_field_channel_heatmap(render, sim, FIELD_CH_EZ, vmax, 1.0, &channel_na);
            break;
        case VIEWPORT_VIZ_OVERLAY:
            render_field_channel_heatmap(render, sim, FIELD_CH_EZ, vmax, 1.0, &channel_na);
            // Skip material overlay/outlines to keep exports clean
            break;
        default:
            render_field_channel_heatmap(render, sim, FIELD_CH_EZ, vmax, 1.0, &channel_na);
            break;
    }

    if (app && app->show_material_outlines) {
        SDL_SetRenderDrawBlendMode(rr, SDL_BLENDMODE_BLEND);
        render_material_outlines(render, sim, vp_scale);
        SDL_SetRenderDrawBlendMode(rr, SDL_BLENDMODE_NONE);
    }
    // Suppress grid, sources, vectors for clean exports

    SDL_Surface* surf = SDL_CreateRGBSurfaceWithFormat(0, target_w, target_h, 32, SDL_PIXELFORMAT_RGBA32);
    if (!surf) {
        SDL_SetRenderTarget(rr, prev_target);
        SDL_RenderSetViewport(rr, &prev_viewport);
        render->scale = prev_scale;
        render->offset_x = prev_off_x;
        render->offset_y = prev_off_y;
        SDL_SetRenderDrawBlendMode(rr, prev_blend);
        SDL_DestroyTexture(tex);
        return nullptr;
    }

    if (SDL_RenderReadPixels(rr, NULL, surf->format->format, surf->pixels, surf->pitch) != 0) {
        SDL_FreeSurface(surf);
        surf = nullptr;
    }

    SDL_SetRenderTarget(rr, prev_target);
    SDL_RenderSetViewport(rr, &prev_viewport);
    render->scale = prev_scale;
    render->offset_x = prev_off_x;
    render->offset_y = prev_off_y;
    SDL_SetRenderDrawBlendMode(rr, prev_blend);
    SDL_DestroyTexture(tex);
    return surf;
}

static double composer_scope_absmax(const Scope* scope) {
    if (!scope || !scope->y || scope->n <= 0) return 1.0;
    double m = 0.0;
    for (int i = 0; i < scope->n; ++i) {
        double v = std::fabs(scope->y[i]);
        if (v > m) m = v;
    }
    if (m <= 1e-9) m = 1.0;
    return m;
}

SDL_Surface* composer_render_scope_surface(AppState* app,
                                           RenderContext* render,
                                           const Scope* scope,
                                           int target_w,
                                           int target_h) {
    if (!render || !render->renderer || !scope) return nullptr;
    if (target_w <= 1 || target_h <= 1) return nullptr;
    SDL_Renderer* rr = render->renderer;
    SDL_Texture* tex = SDL_CreateTexture(rr,
                                         SDL_PIXELFORMAT_RGBA8888,
                                         SDL_TEXTUREACCESS_TARGET,
                                         target_w,
                                         target_h);
    if (!tex) return nullptr;

    SDL_Texture* prev_target = SDL_GetRenderTarget(rr);
    SDL_Rect prev_viewport;
    SDL_RenderGetViewport(rr, &prev_viewport);
    int prev_scale = render->scale;
    float prev_off_x = render->offset_x;
    float prev_off_y = render->offset_y;
    SDL_BlendMode prev_blend = SDL_BLENDMODE_NONE;
    SDL_GetRenderDrawBlendMode(rr, &prev_blend);

    SDL_Rect full = {0, 0, target_w, target_h};
    SDL_SetRenderTarget(rr, tex);
    SDL_RenderSetViewport(rr, &full);
    SDL_SetRenderDrawBlendMode(rr, SDL_BLENDMODE_BLEND);
    double yscale = composer_scope_absmax(scope);
    render_scope(render, scope, 0, 0, target_w, target_h, yscale);

    SDL_Surface* surf = SDL_CreateRGBSurfaceWithFormat(0, target_w, target_h, 32, SDL_PIXELFORMAT_RGBA32);
    if (!surf) {
        SDL_SetRenderTarget(rr, prev_target);
        SDL_RenderSetViewport(rr, &prev_viewport);
        render->scale = prev_scale;
        render->offset_x = prev_off_x;
        render->offset_y = prev_off_y;
        SDL_SetRenderDrawBlendMode(rr, prev_blend);
        SDL_DestroyTexture(tex);
        return nullptr;
    }
    if (SDL_RenderReadPixels(rr, NULL, surf->format->format, surf->pixels, surf->pitch) != 0) {
        SDL_FreeSurface(surf);
        surf = nullptr;
    }

    SDL_SetRenderTarget(rr, prev_target);
    SDL_RenderSetViewport(rr, &prev_viewport);
    render->scale = prev_scale;
    render->offset_x = prev_off_x;
    render->offset_y = prev_off_y;
    SDL_SetRenderDrawBlendMode(rr, prev_blend);
    SDL_DestroyTexture(tex);
    return surf;
}

SDL_Surface* composer_render_fft_surface(AppState* app,
                                         RenderContext* render,
                                         const SimulationState* sim,
                                         const Scope* scope,
                                         int target_w,
                                         int target_h) {
    if (!render || !render->renderer || !sim || !scope) return nullptr;
    if (target_w <= 1 || target_h <= 1) return nullptr;

    static double fft_freq[1024];
    static double fft_mag[1024];
    static double fft_phase[1024];
    static double fft_mag_db[1024];
    int fft_points = compute_scope_fft(scope, sim->dt, fft_freq, fft_mag, fft_phase, IM_ARRAYSIZE(fft_freq));
    if (fft_points < 4) return nullptr;

    const int start_idx = 1;  // skip DC
    int plot_count = fft_points - start_idx;
    double max_db = -1e9;
    const double eps = 1e-9;
    for (int i = 0; i < fft_points; ++i) {
        fft_mag_db[i] = 20.0 * std::log10(fft_mag[i] + eps);
        if (i >= start_idx && fft_mag_db[i] > max_db) max_db = fft_mag_db[i];
    }
    if (max_db < -120.0) max_db = -120.0;
    double min_db = max_db - 80.0;  // 80 dB span

    SDL_Renderer* rr = render->renderer;
    SDL_Texture* tex = SDL_CreateTexture(rr,
                                         SDL_PIXELFORMAT_RGBA8888,
                                         SDL_TEXTUREACCESS_TARGET,
                                         target_w,
                                         target_h);
    if (!tex) return nullptr;

    SDL_Texture* prev_target = SDL_GetRenderTarget(rr);
    SDL_Rect prev_viewport;
    SDL_RenderGetViewport(rr, &prev_viewport);
    SDL_BlendMode prev_blend = SDL_BLENDMODE_NONE;
    SDL_GetRenderDrawBlendMode(rr, &prev_blend);

    SDL_Rect full = {0, 0, target_w, target_h};
    SDL_SetRenderTarget(rr, tex);
    SDL_RenderSetViewport(rr, &full);
    SDL_SetRenderDrawBlendMode(rr, SDL_BLENDMODE_BLEND);

    SDL_Color bg, border, accent;
    composer_theme(&bg, &border, &accent);
    SDL_SetRenderDrawColor(rr, bg.r, bg.g, bg.b, 255);
    SDL_RenderClear(rr);
    SDL_SetRenderDrawColor(rr, border.r, border.g, border.b, 255);
    SDL_RenderDrawRect(rr, &full);

    SDL_SetRenderDrawColor(rr, accent.r, accent.g, accent.b, accent.a);
    for (int k = start_idx + 1; k < fft_points; ++k) {
        double t0 = (double)(k - 1 - start_idx) / (double)(plot_count - 1);
        double t1 = (double)(k - start_idx) / (double)(plot_count - 1);
        double v0 = fft_mag_db[k - 1];
        double v1 = fft_mag_db[k];
        double y0n = (v0 - min_db) / (max_db - min_db);
        double y1n = (v1 - min_db) / (max_db - min_db);
        if (y0n < 0.0) y0n = 0.0;
        if (y0n > 1.0) y0n = 1.0;
        if (y1n < 0.0) y1n = 0.0;
        if (y1n > 1.0) y1n = 1.0;
        int x0 = (int)std::lround(t0 * (double)(target_w - 1));
        int x1 = (int)std::lround(t1 * (double)(target_w - 1));
        int y0 = target_h - 1 - (int)std::lround(y0n * (double)(target_h - 1));
        int y1 = target_h - 1 - (int)std::lround(y1n * (double)(target_h - 1));
        SDL_RenderDrawLine(rr, x0, y0, x1, y1);
    }

    SDL_Surface* surf = SDL_CreateRGBSurfaceWithFormat(0, target_w, target_h, 32, SDL_PIXELFORMAT_RGBA32);
    if (!surf) {
        SDL_SetRenderTarget(rr, prev_target);
        SDL_RenderSetViewport(rr, &prev_viewport);
        SDL_SetRenderDrawBlendMode(rr, prev_blend);
        SDL_DestroyTexture(tex);
        return nullptr;
    }
    if (SDL_RenderReadPixels(rr, NULL, surf->format->format, surf->pixels, surf->pitch) != 0) {
        SDL_FreeSurface(surf);
        surf = nullptr;
    }

    SDL_SetRenderTarget(rr, prev_target);
    SDL_RenderSetViewport(rr, &prev_viewport);
    SDL_SetRenderDrawBlendMode(rr, prev_blend);
    SDL_DestroyTexture(tex);
    return surf;
}

SDL_Surface* composer_render_legend_surface(RenderContext* render,
                                            int target_w,
                                            int target_h) {
    if (!render || !render->renderer) return nullptr;
    if (target_w <= 1 || target_h <= 1) return nullptr;
    SDL_Renderer* rr = render->renderer;
    SDL_Texture* tex = SDL_CreateTexture(rr,
                                         SDL_PIXELFORMAT_RGBA8888,
                                         SDL_TEXTUREACCESS_TARGET,
                                         target_w,
                                         target_h);
    if (!tex) return nullptr;

    SDL_Texture* prev_target = SDL_GetRenderTarget(rr);
    SDL_Rect prev_viewport;
    SDL_RenderGetViewport(rr, &prev_viewport);
    SDL_BlendMode prev_blend = SDL_BLENDMODE_NONE;
    SDL_GetRenderDrawBlendMode(rr, &prev_blend);

    SDL_Rect full = {0, 0, target_w, target_h};
    SDL_SetRenderTarget(rr, tex);
    SDL_RenderSetViewport(rr, &full);
    SDL_SetRenderDrawBlendMode(rr, SDL_BLENDMODE_BLEND);
    SDL_Color bg, border, accent;
    composer_theme(&bg, &border, &accent);
    SDL_SetRenderDrawColor(rr, bg.r, bg.g, bg.b, 255);
    SDL_RenderClear(rr);
    SDL_SetRenderDrawColor(rr, border.r, border.g, border.b, 255);
    SDL_RenderDrawRect(rr, &full);
    render_legend(render, 4, 4, target_w - 8);

    SDL_Surface* surf = SDL_CreateRGBSurfaceWithFormat(0, target_w, target_h, 32, SDL_PIXELFORMAT_RGBA32);
    if (!surf) {
        SDL_SetRenderTarget(rr, prev_target);
        SDL_RenderSetViewport(rr, &prev_viewport);
        SDL_SetRenderDrawBlendMode(rr, prev_blend);
        SDL_DestroyTexture(tex);
        return nullptr;
    }
    if (SDL_RenderReadPixels(rr, NULL, surf->format->format, surf->pixels, surf->pitch) != 0) {
        SDL_FreeSurface(surf);
        surf = nullptr;
    }

    SDL_SetRenderTarget(rr, prev_target);
    SDL_RenderSetViewport(rr, &prev_viewport);
    SDL_SetRenderDrawBlendMode(rr, prev_blend);
    SDL_DestroyTexture(tex);
    return surf;
}

static SDL_Surface* composer_render_measurements_surface(RenderContext* render,
                                                         const AppState* app,
                                                         int target_w,
                                                         int target_h) {
    if (!render || !render->renderer || !app) return nullptr;
    if (target_w <= 1 || target_h <= 1) return nullptr;
    SDL_Renderer* rr = render->renderer;
    SDL_Texture* tex = SDL_CreateTexture(rr,
                                         SDL_PIXELFORMAT_RGBA8888,
                                         SDL_TEXTUREACCESS_TARGET,
                                         target_w,
                                         target_h);
    if (!tex) return nullptr;

    SDL_Texture* prev_target = SDL_GetRenderTarget(rr);
    SDL_Rect prev_viewport;
    SDL_RenderGetViewport(rr, &prev_viewport);
    SDL_BlendMode prev_blend = SDL_BLENDMODE_NONE;
    SDL_GetRenderDrawBlendMode(rr, &prev_blend);

    SDL_Rect full = {0, 0, target_w, target_h};
    SDL_SetRenderTarget(rr, tex);
    SDL_RenderSetViewport(rr, &full);
    SDL_SetRenderDrawBlendMode(rr, SDL_BLENDMODE_BLEND);
    SDL_Color bg, border, accent;
    composer_theme(&bg, &border, &accent);
    SDL_SetRenderDrawColor(rr, bg.r, bg.g, bg.b, 255);
    SDL_RenderClear(rr);
    SDL_SetRenderDrawColor(rr, border.r, border.g, border.b, 255);
    SDL_RenderDrawRect(rr, &full);

    char line0[128];
    char line1[128];
    char line2[128];
    std::snprintf(line0, sizeof(line0), "Distances: %zu", app->measurements.distances.size());
    std::snprintf(line1, sizeof(line1), "Areas: %zu", app->measurements.areas.size());
    std::snprintf(line2, sizeof(line2), "Annotations: %zu", app->measurements.annotations.size());

    SDL_Color text_col = border;
    int tw, th;
    int cursor_y = 8;
    const int gap = 6;

    auto blit_line = [&](const char* text) {
        SDL_Texture* t = render_text(render, text, text_col, &tw, &th);
        if (!t) return;
        SDL_Rect dst = {8, cursor_y, tw, th};
        SDL_RenderCopy(rr, t, NULL, &dst);
        SDL_DestroyTexture(t);
        cursor_y += th + gap;
    };

    blit_line(line0);
    blit_line(line1);
    blit_line(line2);

    SDL_Surface* surf = SDL_CreateRGBSurfaceWithFormat(0, target_w, target_h, 32, SDL_PIXELFORMAT_RGBA32);
    if (!surf) {
        SDL_SetRenderTarget(rr, prev_target);
        SDL_RenderSetViewport(rr, &prev_viewport);
        SDL_SetRenderDrawBlendMode(rr, prev_blend);
        SDL_DestroyTexture(tex);
        return nullptr;
    }
    if (SDL_RenderReadPixels(rr, NULL, surf->format->format, surf->pixels, surf->pitch) != 0) {
        SDL_FreeSurface(surf);
        surf = nullptr;
    }

    SDL_SetRenderTarget(rr, prev_target);
    SDL_RenderSetViewport(rr, &prev_viewport);
    SDL_SetRenderDrawBlendMode(rr, prev_blend);
    SDL_DestroyTexture(tex);
    return surf;
}

SDL_Surface* render_composer_page_surface(AppState* app,
                                           RenderContext* render,
                                           SimulationState* sim,
                                           const Scope* scope,
                                           int page_idx,
                                           bool* out_any_field,
                                           bool* out_any_field_blitted) {
    if (out_any_field) *out_any_field = false;
    if (out_any_field_blitted) *out_any_field_blitted = false;
    if (!app || !render || !render->renderer || !sim) return nullptr;
    ensure_composer_initialized(app);
    if (page_idx < 0 || page_idx >= (int)app->composer_pages.size()) return nullptr;
    const ComposerPage& page = app->composer_pages[page_idx];
    if (app->composer_headless_verbose) {
        std::printf("Composer render page %d items=%zu bg=%.3f,%.3f,%.3f,%.3f transparent=%d\n",
                    page_idx,
                    page.items.size(),
                    page.bg.x, page.bg.y, page.bg.z, page.bg.w,
                    page.transparent_bg ? 1 : 0);
    }

    SDL_Surface* out = SDL_CreateRGBSurfaceWithFormat(0, page.res_w, page.res_h, 32, SDL_PIXELFORMAT_RGBA32);
    if (!out) return nullptr;
    Uint8 alpha = page.transparent_bg ? 0 : (Uint8)(page.bg.w * 255);
    if (app->composer_headless_verbose) {
        std::printf("Composer render fill bg rgba=(%d,%d,%d,%d)\n",
                    (int)(page.bg.x * 255),
                    (int)(page.bg.y * 255),
                    (int)(page.bg.z * 255),
                    (int)alpha);
    }
    SDL_FillRect(out, nullptr,
                 SDL_MapRGBA(out->format,
                             (Uint8)(page.bg.x * 255),
                             (Uint8)(page.bg.y * 255),
                             (Uint8)(page.bg.z * 255),
                             alpha));
    {
        Uint8* p = (Uint8*)out->pixels;
        if (app->composer_headless_verbose) {
            std::printf("  first pixel after bg fill: %u %u %u %u\n", p[0], p[1], p[2], p[3]);
        }
    }
    bool any_field = false;
    bool any_field_blitted = false;

    for (const auto& item : page.items) {
        SDL_Rect dst;
        dst.x = (int)std::lround(item.pos.x);
        dst.y = (int)std::lround(item.pos.y);
        dst.w = (int)std::lround(item.size.x);
        dst.h = (int)std::lround(item.size.y);
        if (app->composer_headless_verbose) {
            std::printf("  item id=%d type=%d pos=(%d,%d) size=(%d,%d)\n",
                        item.id,
                        (int)item.type,
                        dst.x, dst.y, dst.w, dst.h);
        }

        bool blitted = false;
        if (item.type == COMPOSER_FIELD_VIEW || item.type == COMPOSER_REGION) {
            if (item.viewport_idx >= 0 && item.viewport_idx < 4) {
                any_field = true;
                const ViewportInstance& vp = app->viewports[item.viewport_idx];
                if (vp.valid) {
                    bool use_region = (item.type == COMPOSER_REGION);
                    bool prev_outlines = app->show_material_outlines;
                    app->show_material_outlines = false;
                    ViewportInstance vp_clean = vp;
                    vp_clean.show_grid = false;
                    vp_clean.show_sources = false;
                    vp_clean.show_vectors = false;
                    SDL_Surface* src = composer_render_field_surface(app,
                                                                     render,
                                                                     sim,
                                                                     vp_clean,
                                                                     dst.w,
                                                                     dst.h,
                                                                     use_region,
                                                                     item.region_norm);
                    app->show_material_outlines = prev_outlines;
                    if (src) {
                        SDL_Rect dest = {dst.x, dst.y, src->w, src->h};
                        SDL_BlitSurface(src, nullptr, out, &dest);
                        SDL_FreeSurface(src);
                        blitted = true;
                        any_field_blitted = true;
                    }
                }
            }
        }

        if (!blitted && item.type == COMPOSER_SCOPE) {
            SDL_Surface* src = composer_render_scope_surface(app, render, scope, dst.w, dst.h);
            if (src) {
                SDL_Rect dest = {dst.x, dst.y, src->w, src->h};
                SDL_BlitSurface(src, nullptr, out, &dest);
                SDL_FreeSurface(src);
                blitted = true;
            }
        }

        if (!blitted && item.type == COMPOSER_FFT) {
            SDL_Surface* src = composer_render_fft_surface(app, render, sim, scope, dst.w, dst.h);
            if (src) {
                SDL_Rect dest = {dst.x, dst.y, src->w, src->h};
                SDL_BlitSurface(src, nullptr, out, &dest);
                SDL_FreeSurface(src);
                blitted = true;
            }
        }

        if (!blitted && item.type == COMPOSER_LEGEND) {
            SDL_Surface* src = composer_render_legend_surface(render, dst.w, dst.h);
            if (src) {
                SDL_Rect dest = {dst.x, dst.y, src->w, src->h};
                SDL_BlitSurface(src, nullptr, out, &dest);
                SDL_FreeSurface(src);
                blitted = true;
            }
        }

        if (!blitted && item.type == COMPOSER_MEAS) {
            SDL_Surface* src = composer_render_measurements_surface(render, app, dst.w, dst.h);
            if (src) {
                SDL_Rect dest = {dst.x, dst.y, src->w, src->h};
                SDL_BlitSurface(src, nullptr, out, &dest);
                SDL_FreeSurface(src);
                blitted = true;
            }
        }

        if (!blitted) {
            Uint32 col = composer_item_color(item);
            SDL_Rect fill = dst;
            SDL_FillRect(out, &fill, SDL_MapRGBA(out->format,
                                                 (col >> IM_COL32_R_SHIFT) & 0xFF,
                                                 (col >> IM_COL32_G_SHIFT) & 0xFF,
                                                 (col >> IM_COL32_B_SHIFT) & 0xFF,
                                                 255));
            if (app->composer_headless_verbose) {
                std::printf("    filled placeholder color=%08x\n", col);
            }
        }
    }

    // Fallback: if the image is uniform, stamp placeholder rectangles so headless output is never blank.
    auto surface_has_variance = [](SDL_Surface* s) -> bool {
        if (!s) return false;
        Uint8* pixels = (Uint8*)s->pixels;
        int bpp = s->format->BytesPerPixel;
        if (bpp < 3) return false;
        Uint8 r0 = pixels[0], g0 = pixels[1], b0 = pixels[2];
        const int stride = s->pitch;
        for (int y = 0; y < s->h; y += std::max(1, s->h / 16)) {
            Uint8* row = pixels + y * stride;
            for (int x = 0; x < s->w; x += std::max(1, s->w / 16)) {
                Uint8* p = row + x * bpp;
                if (p[0] != r0 || p[1] != g0 || p[2] != b0) return true;
            }
        }
        return false;
    };

    if (!surface_has_variance(out)) {
        if (app->composer_headless_verbose) {
            std::printf("Composer render: uniform surface, stamping %zu placeholders\n", page.items.size());
        }
        for (const auto& item : page.items) {
            SDL_Rect dst;
            dst.x = (int)std::lround(item.pos.x);
            dst.y = (int)std::lround(item.pos.y);
            dst.w = (int)std::lround(item.size.x);
            dst.h = (int)std::lround(item.size.y);
            Uint32 col = composer_item_color(item);
            if (app->composer_headless_verbose) {
                std::printf("    fallback fill id=%d type=%d color=%08x\n", item.id, (int)item.type, col);
            }
            SDL_FillRect(out, &dst, SDL_MapRGBA(out->format,
                                                (col >> IM_COL32_R_SHIFT) & 0xFF,
                                                (col >> IM_COL32_G_SHIFT) & 0xFF,
                                                (col >> IM_COL32_B_SHIFT) & 0xFF,
                                                255));
            SDL_Rect border = dst;
            SDL_Rect lines[4] = {
                {border.x, border.y, border.w, 1},
                {border.x, border.y + border.h - 1, border.w, 1},
                {border.x, border.y, 1, border.h},
                {border.x + border.w - 1, border.y, 1, border.h}
            };
            Uint32 edge = SDL_MapRGBA(out->format, 255, 255, 255, 255);
            for (auto& l : lines) {
                SDL_FillRect(out, &l, edge);
            }
        }
        if (out_any_field_blitted) *out_any_field_blitted = false;
    }

    if (out_any_field) *out_any_field = any_field;
    if (out_any_field_blitted) *out_any_field_blitted = any_field_blitted;
    return out;
}
