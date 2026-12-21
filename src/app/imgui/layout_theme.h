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

enum LayoutPreset {
    LAYOUT_BEGINNER = 0,
    LAYOUT_POWER_USER = 1,
    LAYOUT_ANALYSIS = 2,
    LAYOUT_CANVAS_FIRST = 3
};

// Theme and visual styling helpers -----------------------------------------

enum ThemePreset {
    THEME_PRESET_DARK_PRO = 0,
    THEME_PRESET_BLENDER = 1,
    THEME_PRESET_LIGHT = 2,
    THEME_PRESET_HIGH_CONTRAST = 3
};

constexpr int kColormapCount = 3;

extern const char* const kToolbarWindowName;

extern const char* const ACCENT_NAMES[6];
extern const char* const kColormapNames[kColormapCount];

void draw_toolbar_icon(ImDrawList* dl, ImVec2 pos, ImVec2 size, ToolbarIcon icon, ImU32 col);
void apply_layout_preset(ImGuiID dockspace_id, LayoutPreset preset);
const char* theme_preset_name(ThemePreset preset);
ImVec4 accent_from_palette(int accent_id);
void apply_theme(ThemePreset preset, const ImVec4& accent);
SDL_Color theme_viewport_clear_color(ThemePreset preset);

#endif
