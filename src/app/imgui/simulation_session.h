// Restarting, cloning and syncing the running simulation.
#ifndef EMWAVE_IMGUI_SIMULATION_SESSION_H
#define EMWAVE_IMGUI_SIMULATION_SESSION_H

#include "app_state.h"

SimulationState* clone_simulation_state(const SimulationState* src);
bool rebootstrap_simulation(const SimulationConfig* cfg,
                            SimulationBootstrap* bootstrap,
                            SimulationState** sim_out,
                            Scope* scope,
                            int scale);
void sync_sim_to_wizard_config(SimulationState* sim, WizardState* wizard);
/* Loads configs/<name> and restarts the simulation with it. */
void load_preset(UiSession& ui, const char* name);
void save_configuration(UiSession& ui);
/* Restarts the simulation when a panel asked for it. */
void handle_rebootstrap_request(UiSession& ui);
void step_simulation(UiSession& ui);
void update_frame_timing(UiSession& ui);
/* Follows the field and scope amplitude according to the rescale mode. */
void update_display_scales(UiSession& ui);

#endif
