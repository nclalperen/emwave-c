// Source editing: runtime sync, creation, removal and the Sources panel.
#ifndef EMWAVE_IMGUI_SOURCES_PANEL_H
#define EMWAVE_IMGUI_SOURCES_PANEL_H

#include "app_state.h"

void apply_source_spec_to_runtime_at_time(SimulationState* sim,
                                          int idx,
                                          const SourceConfigSpec* spec,
                                          double current_time);
void toggle_source_active(SimulationState* sim, WizardState* wizard, int idx);
void reapply_all_sources(SimulationState* sim, WizardState* wizard);
void create_new_source_at(WizardState* wizard,
                          SimulationState* sim,
                          AppState* app,
                          int ix,
                          int iy);
void delete_source_at(WizardState* wizard, SimulationState* sim, AppState* app, int idx);
void draw_sources_panel(SimulationState* sim, WizardState& wizard, AppState* app);
int find_source_at_position(const SimulationState* sim, int gx, int gy, int tolerance);

#endif
