// Dock layout presets, colour themes, accents and toolbar icons.
#ifndef EMWAVE_IMGUI_LAYOUT_THEME_H
#define EMWAVE_IMGUI_LAYOUT_THEME_H

#include "app_state.h"

// -----------------------------------------------------------------------------
// Lightweight vector icons for toolbar (drawn via ImDrawList, no textures)
// -----------------------------------------------------------------------------
enum ToolbarIcon {
    ICON_SRC_ADD = 0,
    ICON_BLOCK_ADD,
    ICON_REGION,
    ICON_SNAP,
    ICON_PAINT,
    ICON_RESET_VIEW,
    ICON_LAYOUT,
    ICON_COMPOSER,
    ICON_HELP
};

constexpr int kColormapCount = 3;

extern const char* const kToolbarWindowName;

extern const char* const ACCENT_NAMES[6];
extern const char* const kColormapNames[kColormapCount];

void draw_toolbar_icon(ImDrawList* dl, ImVec2 pos, ImVec2 size, ToolbarIcon icon, ImU32 col);
void apply_layout_preset(ImGuiID dockspace_id, LayoutPreset preset);
const char* theme_preset_name(ThemePreset preset);
ImVec4 accent_from_palette(int accent_id);
/* Re-applies the current theme and accent to ImGui and the SDL renderer. */
void refresh_theme(UiSession& ui);

#endif
