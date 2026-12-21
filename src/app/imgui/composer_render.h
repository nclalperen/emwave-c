// Drawing composer pages (fields, scope, FFT, legend, measurements) to surfaces.
#ifndef EMWAVE_IMGUI_COMPOSER_RENDER_H
#define EMWAVE_IMGUI_COMPOSER_RENDER_H

#include "app_state.h"

SDL_Surface* composer_render_scope_surface(AppState* app,
                                           RenderContext* render,
                                           const Scope* scope,
                                           int target_w,
                                           int target_h);
SDL_Surface* composer_render_fft_surface(AppState* app,
                                         RenderContext* render,
                                         const SimulationState* sim,
                                         const Scope* scope,
                                         int target_w,
                                         int target_h);
SDL_Surface* composer_render_legend_surface(RenderContext* render,
                                            int target_w,
                                            int target_h);
SDL_Surface* render_composer_page_surface(AppState* app,
                                           RenderContext* render,
                                           SimulationState* sim,
                                           const Scope* scope,
                                           int page_idx,
                                           bool* out_any_field,
                                           bool* out_any_field_blitted);

#endif
