// Main menu bar.
#ifndef EMWAVE_IMGUI_MENU_BAR_H
#define EMWAVE_IMGUI_MENU_BAR_H

#include "app_state.h"

void draw_menu_bar(UiSession& ui);
/* The entries of the Layout menu; the "Layout presets" button shows them too. */
void draw_layout_entries(UiSession& ui);
/* Reads custom_layout.ini; call it between two frames only. A damaged file changes nothing. */
void load_layout(UiSession& ui);

#endif
