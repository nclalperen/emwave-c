// Source editing: runtime sync, creation, removal and the Sources panel.
#ifndef EMWAVE_IMGUI_SOURCES_PANEL_H
#define EMWAVE_IMGUI_SOURCES_PANEL_H

#include "app_state.h"
#include "expr.h"

/* Compiles the formula of a source, or returns null. The time of a pulse counts from when its source
   was placed or switched on, as for the Gaussian and Ricker types; any other formula has the scene's. */
ExprProgram* compile_source_formula(const Source& source, char* errbuf, int errbuf_len);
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
/* New Source modal, opened from the source tool. Drawn last so it stays on top. */
void draw_new_source_modal(UiSession& ui);

#endif
