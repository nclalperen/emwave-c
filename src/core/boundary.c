// ============================================================================
// emwave-c: Boundary Conditions (CPML and Mur)
// ============================================================================

#include "boundary.h"
#include "config.h"
#include <math.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>

#ifdef _OPENMP
#include <omp.h>
#endif

static CpmlState* cpml_state(SimulationState* state) {
    return state ? &state->cpml : NULL;
}

void boundary_init(SimulationState* state) {
    CpmlState* cpml = cpml_state(state);
    if (!cpml) return;

    *cpml = (CpmlState){0};
    cpml->boundary_type = BOUNDARY_MUR;
    cpml->enabled = 0;
    cpml->thickness = PML_THICK;
    cpml->preset_idx = 1;

    const CpmlPreset preset = CPML_PRESETS[cpml->preset_idx];
    cpml->sigma_max = preset.smax;
    cpml->kappa_max = preset.kmax;
    cpml->alpha_max = preset.amax;
}

void boundary_shutdown(SimulationState* state) {
    CpmlState* cpml = cpml_state(state);
    if (!cpml) return;

    free(cpml->kx); cpml->kx = NULL;
    free(cpml->bx); cpml->bx = NULL;
    free(cpml->cx); cpml->cx = NULL;
    free(cpml->ky); cpml->ky = NULL;
    free(cpml->by); cpml->by = NULL;
    free(cpml->cy); cpml->cy = NULL;
    cpml->kx_capacity = 0;
    cpml->ky_capacity = 0;
}

void boundary_set_type(SimulationState* state, BoundaryType type) {
    CpmlState* cpml = cpml_state(state);
    if (!cpml) return;
    cpml->boundary_type = type;
    cpml->enabled = (type == BOUNDARY_CPML);
}

BoundaryType boundary_get_type(const SimulationState* state) {
    const CpmlState* cpml = state ? &state->cpml : NULL;
    return cpml ? cpml->boundary_type : BOUNDARY_MUR;
}

int boundary_is_cpml_enabled(const SimulationState* state) {
    const CpmlState* cpml = state ? &state->cpml : NULL;
    return cpml ? cpml->enabled : 0;
}

int cpml_get_preset_index(const SimulationState* state) {
    const CpmlState* cpml = state ? &state->cpml : NULL;
    return cpml ? cpml->preset_idx : 0;
}

/* Grow the three coefficient arrays of one axis to `count` entries. */
static int ensure_axis_capacity(double** k, double** b, double** c, int* capacity, int count) {
    if (count <= *capacity) return 1;

    double** arrays[3] = {k, b, c};
    for (int a = 0; a < 3; a++) {
        double* grown = (double*)realloc(*arrays[a], sizeof(double) * (size_t)count);
        if (!grown) {
            fprintf(stderr, "Failed to allocate CPML coefficients\n");
            return 0;
        }
        *arrays[a] = grown;
    }
    *capacity = count;
    return 1;
}

/* CPML presets, from the thinnest and cheapest layer to the strongest one.
 * Columns: name, sigma scale (see CpmlPreset), kappa_max, alpha_max [S/m], cells. */
const CpmlPreset CPML_PRESETS[3] = {
    {"Gentle",     1.3, 5.0, 0.05, 10},
    {"Default",    1.3, 5.0, 0.05, 12},
    {"Aggressive", 1.0, 1.0, 0.10, 16},
};

/* Zero all CPML auxiliary fields */
void cpml_zero_psi(SimulationState* state) {
    if (!state) return;
    size_t cells = (size_t)state->nx * (size_t)state->ny;
    if (state->psi_Ezx_data) memset(state->psi_Ezx_data, 0, sizeof(double) * cells);
    if (state->psi_Ezy_data) memset(state->psi_Ezy_data, 0, sizeof(double) * cells);
    if (state->psi_Hyx_data) memset(state->psi_Hyx_data, 0, sizeof(double) * cells);
    if (state->psi_Hxy_data) memset(state->psi_Hxy_data, 0, sizeof(double) * cells);
}

/* Fill the coefficients of one axis with n cells of size d.
 * Entries 0..n-1 belong to the E nodes (position i), entries n..2n-1 to the H
 * nodes half a cell further on (position i + 1/2). Grading both field components
 * at their true positions is what keeps the layer matched on the Yee grid. */
static void build_axis_coeffs(const CpmlState* cpml, int n, double d, double dt,
                              double* k, double* b, double* c) {
    const double order = 3.0;  /* cubic grading */
    const double eta0 = sqrt(MU0 / EPS0);
    const double thickness = (double)cpml->thickness;
    /* Standard optimum for a polynomial-graded layer (Taflove & Hagness, ch. 7).
     * It depends on the cell size, so it has to follow every grid change. */
    const double sigma_opt = 0.8 * (order + 1.0) / (eta0 * d);
    const double sigma_max = cpml->sigma_max * sigma_opt;

    for (int idx = 0; idx < 2 * n; idx++) {
        double pos = (idx < n) ? idx : (idx - n) + 0.5;
        double from_wall = fmin(pos, (n - 1) - pos);
        double depth = (thickness - from_wall) / thickness;  /* 0 at the inner edge, 1 at the wall */
        if (depth <= 0.0) {
            k[idx] = 1.0;
            b[idx] = 1.0;
            c[idx] = 0.0;
            continue;
        }
        if (depth > 1.0) depth = 1.0;

        double grade = pow(depth, order);
        double sigma = sigma_max * grade;
        double kappa = 1.0 + (cpml->kappa_max - 1.0) * grade;
        double alpha = cpml->alpha_max * (1.0 - depth);

        k[idx] = kappa;
        b[idx] = exp(-(sigma / kappa + alpha) * dt / EPS0);
        c[idx] = sigma * (b[idx] - 1.0) /
                 (kappa * (sigma + kappa * alpha) + DIVISION_SAFETY_EPSILON);
    }
}

/* Build CPML coefficients for the current grid and timestep */
void cpml_build_coeffs(SimulationState* state) {
    CpmlState* cpml = cpml_state(state);
    if (!cpml) return;

    if (!ensure_axis_capacity(&cpml->kx, &cpml->bx, &cpml->cx, &cpml->kx_capacity, 2 * state->nx) ||
        !ensure_axis_capacity(&cpml->ky, &cpml->by, &cpml->cy, &cpml->ky_capacity, 2 * state->ny)) {
        return;
    }
    build_axis_coeffs(cpml, state->nx, state->dx, state->dt, cpml->kx, cpml->bx, cpml->cx);
    build_axis_coeffs(cpml, state->ny, state->dy, state->dt, cpml->ky, cpml->by, cpml->cy);
}

/* Apply a CPML preset */
void cpml_apply_preset(SimulationState* state, int idx) {
    if (!state) return;
    CpmlState* cpml = cpml_state(state);
    if (!cpml) return;
    int n = sizeof(CPML_PRESETS) / sizeof(CPML_PRESETS[0]);
    if (idx < 0) idx = 0;
    if (idx >= n) idx = n - 1;

    cpml->preset_idx = idx;
    cpml->sigma_max = CPML_PRESETS[idx].smax;
    cpml->kappa_max = CPML_PRESETS[idx].kmax;
    cpml->alpha_max = CPML_PRESETS[idx].amax;
    cpml->thickness = CPML_PRESETS[idx].thick;

    /* Validate CPML thickness doesn't exceed grid size */
    int min_dim = (state->nx < state->ny ? state->nx : state->ny);
    int max_thickness = min_dim / 2 - 1;
    if (cpml->thickness > max_thickness) {
        fprintf(stderr, "Warning: CPML thickness %d exceeds safe limit %d, clamping\n",
                cpml->thickness, max_thickness);
        cpml->thickness = max_thickness;
    }
    if (cpml->thickness < 1) cpml->thickness = 1;

    cpml_build_coeffs(state);
}

/* Remember Ez on the two outermost lines of every side, which is all that
 * apply_mur_boundaries() needs from the previous timestep. */
void mur_save_edges(SimulationState* state) {
    int nx = state->nx;
    int ny = state->ny;
    if (nx < 2 || ny < 2) return;

    const int rows[4] = {0, 1, nx - 2, nx - 1};
    for (int r = 0; r < 4; r++) {
        memcpy(state->Ez_old[rows[r]], state->Ez[rows[r]], sizeof(double) * (size_t)ny);
    }
    for (int i = 0; i < nx; i++) {
        state->Ez_old[i][0] = state->Ez[i][0];
        state->Ez_old[i][1] = state->Ez[i][1];
        state->Ez_old[i][ny - 2] = state->Ez[i][ny - 2];
        state->Ez_old[i][ny - 1] = state->Ez[i][ny - 1];
    }
}

/* Apply Mur first-order absorbing boundaries */
void apply_mur_boundaries(SimulationState* state) {
    double dx = state->dx;
    double dy = state->dy;
    double dt = state->dt;

    /* Top and bottom boundaries (y-direction) */
    int nx = state->nx;
    int ny = state->ny;
    if (nx < 2 || ny < 2) return;

    int i;
#ifdef _OPENMP
    #pragma omp parallel for
#endif
    for (i = 1; i < nx - 1; i++) {
        /* Bottom boundary (j=0) - use local wave speed */
        double epsr_bot = state->epsr[i][1];
        double c_bot = c0 / sqrt(epsr_bot);
        state->Ez[i][0] = state->Ez_old[i][1] +
                          ((c_bot*dt - dy)/(c_bot*dt + dy)) * (state->Ez[i][1] - state->Ez_old[i][0]);

        /* Top boundary (j=NY-1) */
        double epsr_top = state->epsr[i][ny-2];
        double c_top = c0 / sqrt(epsr_top);
        state->Ez[i][ny-1] = state->Ez_old[i][ny-2] +
                             ((c_top*dt - dy)/(c_top*dt + dy)) * (state->Ez[i][ny-2] - state->Ez_old[i][ny-1]);
    }

    /* Left and right boundaries (x-direction) */
    int j;
#ifdef _OPENMP
    #pragma omp parallel for
#endif
    for (j = 1; j < ny - 1; j++) {
        /* Left boundary (i=0) */
        double epsr_left = state->epsr[1][j];
        double c_left = c0 / sqrt(epsr_left);
        state->Ez[0][j] = state->Ez_old[1][j] +
                          ((c_left*dt - dx)/(c_left*dt + dx)) * (state->Ez[1][j] - state->Ez_old[0][j]);

        /* Right boundary (i=NX-1) */
        double epsr_right = state->epsr[nx-2][j];
        double c_right = c0 / sqrt(epsr_right);
        state->Ez[nx-1][j] = state->Ez_old[nx-2][j] +
                             ((c_right*dt - dx)/(c_right*dt + dx)) * (state->Ez[nx-2][j] - state->Ez_old[nx-1][j]);
    }
}
