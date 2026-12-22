// Outline colours of the main app's highlighted blocks. Plain C, because colormap_test checks them.
// A normal block uses ui_render_block_outline_color(). None of them is on a field colour scale.
#ifndef EMWAVE_IMGUI_BLOCK_OUTLINE_COLORS_H
#define EMWAVE_IMGUI_BLOCK_OUTLINE_COLORS_H

#include <SDL2/SDL.h>

static const SDL_Color BLOCK_OUTLINE_SELECTED = {0, 255, 0, 255};
static const SDL_Color BLOCK_OUTLINE_MATERIAL_SELECTED = {255, 0, 255, 255};

#endif
