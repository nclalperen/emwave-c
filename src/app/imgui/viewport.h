// Viewport geometry (split layouts, zoom, pan) and field/material drawing.
#ifndef EMWAVE_IMGUI_VIEWPORT_H
#define EMWAVE_IMGUI_VIEWPORT_H

#include "app_state.h"

static constexpr float kDefaultViewportZoom = 2.0f;

double clamp01(double v);
int normalized_to_cell_index(double frac, int n);
ImVec2 compute_viewport_offset(const ViewportInstance& vp,
                               const SimulationState* sim,
                               int scale);
int compute_grid_step_from_scale(int scale);
void compute_viewport_layout(AppState* app,
                             ImVec2 container_size);
int get_viewport_at_mouse(const AppState& app, int mx, int my);
void clamp_pan_offset(ViewportInstance* vp,
                      const SimulationState* sim,
                      int scale);
void apply_zoom_at_point(ViewportInstance* vp,
                         RenderContext* render,
                         const SimulationState* sim,
                         int* scale,
                         float focus_x,
                         float focus_y,
                         float zoom_multiplier,
                         bool smooth);
void reset_view_transform(ViewportInstance* vp,
                          RenderContext* render,
                          const SimulationState* sim,
                          int* scale,
                          float default_zoom);
void render_grid_overlay(RenderContext* render, const SimulationState* sim, SDL_Color color, int grid_step);
void render_material_distribution(RenderContext* render,
                                  const SimulationState* sim,
                                  int scale);
void render_material_overlay(RenderContext* render,
                             const SimulationState* sim,
                             int scale,
                             float alpha);
void render_material_outlines(RenderContext* render,
                              const SimulationState* sim,
                              int scale);

#endif
