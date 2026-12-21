// Scene, grid, run settings, probes and log panels.
#ifndef EMWAVE_IMGUI_PANELS_H
#define EMWAVE_IMGUI_PANELS_H

#include "app_state.h"

void draw_scene_panel(const SimulationState* sim, const WizardState& wizard);
void draw_grid_panel(WizardState* wizard, AppState* app);
void draw_run_settings_panel(WizardState* wizard, AppState* app);
void draw_probes_panel(const SimulationState* sim);
void draw_log_panel(AppState* app);
void draw_run_controls_panel(UiSession& ui);

#endif
