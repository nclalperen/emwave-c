// Distance, area and annotation measurements.
#ifndef EMWAVE_IMGUI_MEASUREMENTS_H
#define EMWAVE_IMGUI_MEASUREMENTS_H

#include "app_state.h"

void close_area_measurement(AppState* app, const SimulationState* sim);
void draw_measurement_history_panel(AppState* app);
void draw_annotation_popup(AppState* app);
/* Finished and in-progress areas, and annotations. */
void draw_area_overlay(UiSession& ui, const ViewportInstance* active_vp, int active_scale, ImDrawList* dl);
/* Ruler line, cursor readout and source tool hint. */
void draw_ruler_overlay(UiSession& ui, const ViewportInstance* active_vp, int active_scale, ImDrawList* dl);

#endif
