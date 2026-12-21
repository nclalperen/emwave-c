// Print Composer: pages, items, layout files and the editor window.
#ifndef EMWAVE_IMGUI_COMPOSER_H
#define EMWAVE_IMGUI_COMPOSER_H

#include "app_state.h"

void composer_add_item(AppState* app,
                       ComposerPage& page,
                       ComposerItemType type,
                       int viewport_idx,
                       ImVec2 pos,
                       ImVec2 size);
void composer_apply_template(AppState* app, ComposerPage& page, int tmpl_idx);
void ensure_composer_initialized(AppState* app);
ImU32 composer_item_color(const ComposerItem& item);
void draw_print_composer_contents(AppState* app, SDL_Renderer* renderer, SimulationState* sim, Scope* scope, RenderContext* render_ctx);
bool composer_load_layout_json(AppState* app, const char* path);

#endif
