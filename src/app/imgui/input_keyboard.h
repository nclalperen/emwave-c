// Keyboard shortcuts.
#ifndef EMWAVE_IMGUI_INPUT_KEYBOARD_H
#define EMWAVE_IMGUI_INPUT_KEYBOARD_H

#include "app_state.h"

void handle_key_down(UiSession& ui, const SDL_Event& e);
void reset_all_views(UiSession& ui);
void toggle_paint_mode(UiSession& ui);
void show_grid_in_all_views(AppState* app, bool show);

#endif
