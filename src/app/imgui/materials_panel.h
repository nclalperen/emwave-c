// Material library windows, material blocks and painting.
#ifndef EMWAVE_IMGUI_MATERIALS_PANEL_H
#define EMWAVE_IMGUI_MATERIALS_PANEL_H

#include "app_state.h"
#include "core/material_library.h"

void create_block_at(WizardState* wizard,
                     SimulationBootstrap* bootstrap,
                     SimulationState* sim,
                     AppState* app,
                     int ix,
                     int iy);
void draw_material_browser(AppState* app, int* active_material_id);
bool rect_matches_material(const MaterialRectSpec& r, const Material* mat);
void draw_material_legend(AppState* app,
                          SimulationState* sim,
                          WizardState* wizard,
                          SimulationBootstrap* bootstrap);
void apply_selected_paint(SimulationState* sim,
                          int gx,
                          int gy,
                          int brush_radius,
                          int paint_material_type,
                          double paint_epsilon);
void apply_paint_with_material(SimulationState* sim,
                               int gx,
                               int gy,
                               int brush_radius,
                               int material_id);
void apply_wizard_materials_to_sim(const WizardState& wizard,
                                   SimulationBootstrap* bootstrap,
                                   SimulationState* sim);
void draw_blocks_panel(WizardState& wizard,
                       SimulationBootstrap* bootstrap,
                       SimulationState* sim,
                       AppState* app);
/* New Block modal, opened after dragging a block. */
void draw_new_block_modal(UiSession& ui);

#endif
