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

#endif
