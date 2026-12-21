/* The optimised fdtd_step() against a plain cell-by-cell version of the scheme.
 *
 * reference_step() is the loop the solver used before it was optimised, kept as
 * simple as possible: no fusing, no flat arrays, every coefficient worked out in
 * place. Change it only if the physics is meant to change.
 *
 * One detail differs from the old loop: that one added 1e-20 to eps (about 1e-11)
 * in the loss term, which shifted fields in lossy scenes by less than 1e-10. */
#include "physics_test.h"

#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#define NX_SCENE 160
#define NY_SCENE 140
#define CELLS (NX_SCENE * NY_SCENE)

static int in_layer(int i, int first_far, int thickness) {
    return i < thickness || i >= first_far;
}

static void reference_step(SimulationState* s) {
    const int nx = s->nx, ny = s->ny;
    const double dx = s->dx, dy = s->dy, dt = s->dt;
    const CpmlState* p = &s->cpml;
    const int on = p->enabled, thick = p->thickness;

    memcpy(s->Ez_old_data, s->Ez_data, sizeof(double) * (size_t)nx * (size_t)ny);

    for (int i = 0; i < nx - 1; i++) {
        for (int j = 0; j < ny - 1; j++) {
            double dEdy = (s->Ez[i][j + 1] - s->Ez[i][j]) / dy;
            if (on && in_layer(j, ny - 1 - thick, thick)) {
                s->psi_Ezy[i][j] = p->by[ny + j] * s->psi_Ezy[i][j] + p->cy[ny + j] * dEdy;
                dEdy = dEdy / p->ky[ny + j] + s->psi_Ezy[i][j];
            }
            double dEdx = (s->Ez[i + 1][j] - s->Ez[i][j]) / dx;
            if (on && in_layer(i, nx - 1 - thick, thick)) {
                s->psi_Ezx[i][j] = p->bx[nx + i] * s->psi_Ezx[i][j] + p->cx[nx + i] * dEdx;
                dEdx = dEdx / p->kx[nx + i] + s->psi_Ezx[i][j];
            }
            s->Hx[i][j] -= (dt / MU0) * dEdy;
            s->Hy[i][j] += (dt / MU0) * dEdx;
            if (s->tag_grid[i][j] == 2) s->Hx[i][j] = s->Hy[i][j] = 0.0;
        }
    }

    for (int i = 1; i < nx; i++) {
        for (int j = 1; j < ny; j++) {
            double dHdx = (s->Hy[i][j] - s->Hy[i - 1][j]) / dx;
            if (on && in_layer(i, nx - thick, thick)) {
                s->psi_Hyx[i][j] = p->bx[i] * s->psi_Hyx[i][j] + p->cx[i] * dHdx;
                dHdx = dHdx / p->kx[i] + s->psi_Hyx[i][j];
            }
            double dHdy = (s->Hx[i][j] - s->Hx[i][j - 1]) / dy;
            if (on && in_layer(j, ny - thick, thick)) {
                s->psi_Hxy[i][j] = p->by[j] * s->psi_Hxy[i][j] + p->cy[j] * dHdy;
                dHdy = dHdy / p->ky[j] + s->psi_Hxy[i][j];
            }
            double eps = fdtd_epsilon_at(s, i, j);
            double loss = 0.5 * fdtd_sigma_at(s, i, j) * dt / eps;
            s->Ez[i][j] = (1.0 - loss) / (1.0 + loss) * s->Ez[i][j] +
                          (dt / eps) / (1.0 + loss) * (dHdx - dHdy);
            if (s->tag_grid[i][j] == 1) s->Ez[i][j] = 0.0;
        }
    }

    if (!on) apply_mur_boundaries(s);
    inject_all_sources(s);
    s->timestep++;
}

static void fill(SimulationState* s, int i0, int i1, int j0, int j1,
                 double epsr, double sigma, unsigned char tag) {
    for (int i = i0; i < i1; i++) {
        for (int j = j0; j < j1; j++) {
            s->epsr[i][j] = epsr;
            s->sigma_map[i][j] = sigma;
            s->tag_grid[i][j] = tag;
        }
    }
}

/* Dielectric and lossy blocks that run into the walls, metal and PMC strips. */
static SimulationState* make_scene(BoundaryType boundary, int preset) {
    SimulationState* s = make_sim(NX_SCENE, NY_SCENE, 1.5e-3, 1.2e-3);
    cpml_apply_preset(s, preset);
    boundary_set_type(s, boundary);
    s->sources[0].type = SRC_CW;
    set_source(s, 50, 70, 4e9);
    fill(s, 80, 110, 0, NY_SCENE, 4.0, 0.0, 0);
    fill(s, 80, 110, 60, NY_SCENE, 4.0, 0.2, 0);
    fill(s, 30, 31, 20, 60, 1.0, 0.0, 1);
    fill(s, 60, 61, 90, 110, 1.0, 0.0, 2);
    return s;
}

static double difference(const double* a, const double* b) {
    double error = 0.0, peak = 0.0;
    for (int n = 0; n < CELLS; n++) {
        double d = fabs(a[n] - b[n]);
        if (isnan(d)) return d;
        error = fmax(error, d);
        peak = fmax(peak, fabs(a[n]));
    }
    return error / peak;
}

static void compare(const char* name, BoundaryType boundary, int preset, int threads, int edit) {
#ifdef _OPENMP
    omp_set_num_threads(threads);
#else
    (void)threads;
#endif
    SimulationState* sims[2] = {make_scene(boundary, preset), make_scene(boundary, preset)};
    for (int t = 0; t < 1000; t++) {
        /* Write to the maps behind the solver's back, as the painting code does. */
        if (edit && t == 300) {
            for (int k = 0; k < 2; k++) {
                fill(sims[k], 40, 70, 30, 50, 2.5, 0.05, 0);
                fill(sims[k], 100, 104, 10, 130, 1.0, 0.0, 1);
            }
        }
        if (edit && t == 600) {
            for (int k = 0; k < 2; k++) fdtd_update_grid_for_freq(sims[k], 3e9);
        }
        reference_step(sims[0]);
        fdtd_step(sims[1]);
    }
    char label[96];
    snprintf(label, sizeof(label), "Ez difference, %s, %d thread(s)", name, threads);
    check_below(label, difference(sims[0]->Ez_data, sims[1]->Ez_data), 1e-12);
    snprintf(label, sizeof(label), "Hx difference, %s, %d thread(s)", name, threads);
    check_below(label, difference(sims[0]->Hx_data, sims[1]->Hx_data), 1e-12);
    snprintf(label, sizeof(label), "Hy difference, %s, %d thread(s)", name, threads);
    check_below(label, difference(sims[0]->Hy_data, sims[1]->Hy_data), 1e-12);
    fdtd_free(sims[0]);
    fdtd_free(sims[1]);
}

int main(void) {
    compare("CPML Gentle", BOUNDARY_CPML, 0, 1, 0);
    compare("CPML Default", BOUNDARY_CPML, 1, 1, 0);
    compare("CPML Default", BOUNDARY_CPML, 1, 3, 0);
    compare("CPML Aggressive", BOUNDARY_CPML, 2, 1, 0);
    compare("Mur", BOUNDARY_MUR, 1, 1, 0);
    compare("Mur", BOUNDARY_MUR, 1, 3, 0);
    compare("edited while running", BOUNDARY_CPML, 1, 1, 1);
    return physics_result();
}
