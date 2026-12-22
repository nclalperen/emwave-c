// Right-click menu of the viewport.
#ifndef EMWAVE_IMGUI_VIEWPORT_CONTEXT_MENU_H
#define EMWAVE_IMGUI_VIEWPORT_CONTEXT_MENU_H

#include "app_state.h"

void draw_viewport_context_menu(UiSession& ui, ViewportInstance* active_vp, int active_scale);
/* Saves the snapshot asked for in the menu. Call it after the frame is drawn and before it is shown. */
void take_requested_snapshot(UiSession& ui);

#endif
