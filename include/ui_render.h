// ============================================================================
// emwave-c: UI Rendering Interface
// This module contains ALL SDL2 rendering code
// Perfect isolation for future UI/UX overhaul
// ============================================================================

#ifndef EMWAVE_UI_RENDER_H
#define EMWAVE_UI_RENDER_H

#include "types.h"
#include "ui_controls.h"
#include "ui_layout.h"
#include <SDL2/SDL.h>
#include <SDL2/SDL_ttf.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Rendering context structure */
typedef struct {
    SDL_Window* window;
    SDL_Renderer* renderer;
    TTF_Font* font;
    int scale;
    float offset_x;
    float offset_y;
    int logical_w;
    int logical_h;
    int menu_bar_height;
    int timeline_height;
    int left_panel_width;
    int right_panel_width;
    /* The picture of the grid, one pixel per cell. See render_cells_begin(). */
    SDL_Texture* cells;
    int cells_w;
    int cells_h;
    Uint64 frame_due;  /* see render_wait_for_next_frame() */
} RenderContext;

/* Initialization */
RenderContext* render_init(const char* title, int width, int height);
void render_free(RenderContext* ctx);

/* Main rendering function */
void render_frame(RenderContext* ctx, const SimulationState* state, UIState* ui,
                  const Scope* scope, double fps_avg);

typedef enum {
    FIELD_CH_EZ = 0,
    FIELD_CH_EZ_ABS = 1,
    FIELD_CH_HX = 2,
    FIELD_CH_HY = 3,
    FIELD_CH_H_MAG = 4,
    FIELD_CH_SX = 5,
    FIELD_CH_SY = 6,
    FIELD_CH_S_MAG = 7,
    FIELD_CH_EX = 8,
    FIELD_CH_EY = 9,
    FIELD_CH_HZ = 10
} FieldChannel;

/* Waits until UI_FRAME_MS after the last frame was due. Only what is left of that time, so
   the frames come evenly however long the work took. */
void render_wait_for_next_frame(RenderContext* ctx);

/* Draws nx by ny cells as one image. Fill the pixel of cell (i, j) at [j * row + i] with
   render_cell_pixel(), every one of them, then call render_cells_end(), which puts the
   corner of cell (0, 0) at (x, y) and makes each cell ctx->scale pixels wide.
   render_cells_begin() returns NULL if there is no image; then don't call the end. */
Uint32* render_cells_begin(RenderContext* ctx, int nx, int ny, int* row);
void render_cells_end(RenderContext* ctx, int x, int y, SDL_BlendMode blend);

static inline Uint32 render_cell_pixel(SDL_Color c) {
    return ((Uint32)c.a << 24) | ((Uint32)c.r << 16) | ((Uint32)c.g << 8) | (Uint32)c.b;
}

/* Individual rendering components */
double render_field_heatmap(RenderContext* ctx, const SimulationState* state,
                            double vmax, double color_scale);
double render_field_channel_heatmap(RenderContext* ctx,
                                   const SimulationState* state,
                                   FieldChannel channel,
                                   double vmax,
                                   double color_scale,
                                    bool* out_not_available);
/* Size of the wave in one view, to use as vmax: 99.5% of the cells stay below it. Not simply
   the largest value, because that sits at the source and would leave the wave dark. At least
   a twentieth of the largest, for the first steps, when the wave covers only a few cells.
   0 if the field is empty. */
double render_field_channel_size(const SimulationState* state, FieldChannel channel);
void render_sources(RenderContext* ctx, const Source* sources);
void render_block_outlines(RenderContext* ctx, const SimulationState* state);
void render_colorbar(RenderContext* ctx, const RenderLayout* layout,
                     ColorMapMode mode);
double render_scope(RenderContext* ctx, const Scope* scope, int x, int y, int w, int h, double yscale);
void render_info_panel(RenderContext* ctx, const SimulationState* state, const UIState* ui,
                       double fps_avg, const RenderLayout* layout);
void render_legend(RenderContext* ctx, int x, int y, int max_width);

/* Text rendering helpers */
SDL_Texture* render_text(RenderContext* ctx, const char* text, SDL_Color color, int* w, int* h);
SDL_Texture* render_text_wrapped(RenderContext* ctx, const char* text, SDL_Color color,
                                  unsigned int wrap_width, int* outw, int* outh);

/* Slider rendering */
void slider_draw(RenderContext* ctx, const Slider* slider);

/* Screenshot */
int save_screenshot(RenderContext* ctx, const char* filename);

/* Global visual controls for simple front-ends (e.g., ImGui) */
void ui_render_set_theme(ThemeMode mode, int accent_index);
void ui_render_set_colormap(ColorMapMode mode);

/* Colour at t in [0, 1]. For a signed field, 0.5 is zero, 1 the largest plus, 0 the largest minus. */
SDL_Color ui_render_colormap_color(ColorMapMode mode, double t);

/* Colour of the block outlines. It is on none of the field's colour scales. */
SDL_Color ui_render_block_outline_color(void);

#ifdef __cplusplus
}
#endif

#endif /* EMWAVE_UI_RENDER_H */
