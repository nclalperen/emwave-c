#include "simulation_session.h"

#include "analysis.h"
#include "fdtd_core.h"

#include <cstdio>
#include <cstring>

SimulationState* clone_simulation_state(const SimulationState* src) {
    if (!src) return nullptr;
    SimulationState* dst = fdtd_init(&src->config);
    if (!dst) return nullptr;
    int nxy = src->nx * src->ny;
    auto copy_buf = [](void* dstb, const void* srcb, size_t bytes) {
        if (dstb && srcb && bytes > 0) std::memcpy(dstb, srcb, bytes);
    };
    copy_buf(dst->Ez_data, src->Ez_data, sizeof(double) * nxy);
    copy_buf(dst->Hx_data, src->Hx_data, sizeof(double) * nxy);
    copy_buf(dst->Hy_data, src->Hy_data, sizeof(double) * nxy);
    copy_buf(dst->Ez_old_data, src->Ez_old_data, sizeof(double) * nxy);
    copy_buf(dst->psi_Ezx_data, src->psi_Ezx_data, sizeof(double) * nxy);
    copy_buf(dst->psi_Ezy_data, src->psi_Ezy_data, sizeof(double) * nxy);
    copy_buf(dst->psi_Hyx_data, src->psi_Hyx_data, sizeof(double) * nxy);
    copy_buf(dst->psi_Hxy_data, src->psi_Hxy_data, sizeof(double) * nxy);
    copy_buf(dst->epsr_data, src->epsr_data, sizeof(double) * nxy);
    copy_buf(dst->sigma_map_data, src->sigma_map_data, sizeof(double) * nxy);
    copy_buf(dst->tag_grid_data, src->tag_grid_data, sizeof(unsigned char) * nxy);
    dst->timestep = src->timestep;
    dst->freq = src->freq;
    dst->step_Ez_absmax = src->step_Ez_absmax;
    dst->ports_on = src->ports_on;
    std::memcpy(dst->sources, src->sources, sizeof(dst->sources));
    for (int i = 0; i < MAX_PORTS; ++i) {
        dst->ports[i].active = src->ports[i].active;
        dst->ports[i].head = src->ports[i].head;
        dst->ports[i].n = src->ports[i].n;
        dst->ports[i].len = src->ports[i].len;
        dst->ports[i].x = src->ports[i].x;
        dst->ports[i].y0 = src->ports[i].y0;
        dst->ports[i].y1 = src->ports[i].y1;
        copy_buf(dst->ports[i].V, src->ports[i].V, sizeof(double) * src->ports[i].n);
        copy_buf(dst->ports[i].I, src->ports[i].I, sizeof(double) * src->ports[i].n);
    }
    // CPML buffers
    copy_buf(dst->cpml.kx, src->cpml.kx, sizeof(double) * dst->cpml.kx_capacity);
    copy_buf(dst->cpml.bx, src->cpml.bx, sizeof(double) * dst->cpml.kx_capacity);
    copy_buf(dst->cpml.cx, src->cpml.cx, sizeof(double) * dst->cpml.kx_capacity);
    copy_buf(dst->cpml.ky, src->cpml.ky, sizeof(double) * dst->cpml.ky_capacity);
    copy_buf(dst->cpml.by, src->cpml.by, sizeof(double) * dst->cpml.ky_capacity);
    copy_buf(dst->cpml.cy, src->cpml.cy, sizeof(double) * dst->cpml.ky_capacity);
    dst->cpml.enabled = src->cpml.enabled;
    dst->cpml.thickness = src->cpml.thickness;
    dst->cpml.preset_idx = src->cpml.preset_idx;
    dst->cpml.sigma_max = src->cpml.sigma_max;
    dst->cpml.kappa_max = src->cpml.kappa_max;
    dst->cpml.alpha_max = src->cpml.alpha_max;
    dst->cpml.boundary_type = src->cpml.boundary_type;
    return dst;
}

bool rebootstrap_simulation(const SimulationConfig* cfg,
                            SimulationBootstrap* bootstrap,
                            SimulationState** sim_out,
                            Scope* scope,
                            int scale) {
    if (!cfg || !bootstrap || !sim_out || !scope) return false;

    simulation_bootstrap_shutdown(bootstrap);

    if (!simulation_bootstrap_with_config(cfg, bootstrap)) {
        std::fprintf(stderr, "Failed to reinitialise simulation from wizard configuration\n");
        return false;
    }

    *sim_out = bootstrap->sim;

    scope_free(scope);
    if (!scope_init(scope, (*sim_out)->nx * scale)) {
        std::fprintf(stderr, "Failed to initialise oscilloscope after rebootstrap\n");
        simulation_bootstrap_shutdown(bootstrap);
        *sim_out = NULL;
        return false;
    }

    return true;
}

void sync_sim_to_wizard_config(SimulationState* sim, WizardState* wizard) {
    if (!sim || !wizard) return;

    int nx = sim->nx;
    int ny = sim->ny;
    double nx1 = (nx > 1) ? (double)(nx - 1) : 1.0;
    double ny1 = (ny > 1) ? (double)(ny - 1) : 1.0;

    int max_src = wizard->cfg.source_count;
    if (max_src < 0) max_src = 0;
    if (max_src > MAX_SRC) max_src = MAX_SRC;

    for (int i = 0; i < max_src; ++i) {
        const Source& s = sim->sources[i];
        SourceConfigSpec* spec = &wizard->cfg.source_configs[i];
        spec->active = s.active ? 1 : 0;
        spec->x = (double)s.ix / nx1;
        spec->y = (double)s.iy / ny1;
        spec->type = s.type;
        spec->field = s.field;
        spec->amp = s.amp;
        spec->freq = s.freq;
        spec->sigma2 = s.sigma2;
        /* Expr text is not round-tripped here; leave cfg.expr as-is. */
    }
}
