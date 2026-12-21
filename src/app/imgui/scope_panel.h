// Oscilloscope data analysis.
#ifndef EMWAVE_IMGUI_SCOPE_PANEL_H
#define EMWAVE_IMGUI_SCOPE_PANEL_H

#include "app_state.h"

int compute_scope_fft(const Scope* scope,
                      double dt,
                      double* freq,
                      double* mag,
                      double* phase,
                      int max_fft);
void draw_scope_panel(UiSession& ui);

#endif
