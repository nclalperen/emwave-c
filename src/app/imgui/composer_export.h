// Writing composer pages to images, GIF and video through ffmpeg.
#ifndef EMWAVE_IMGUI_COMPOSER_EXPORT_H
#define EMWAVE_IMGUI_COMPOSER_EXPORT_H

#include "app_state.h"

bool export_composer_page(AppState* app,
                          RenderContext* render,
                          SimulationState* sim,
                          const Scope* scope,
                          int page_idx);
bool export_composer_animation(AppState* app,
                               RenderContext* render,
                               SimulationState* sim,
                               const Scope* scope,
                               int page_idx,
                               bool preview_only);
bool has_ffmpeg();
/* Runs exports the composer window asked for. */
void process_composer_requests(UiSession& ui);

#endif
