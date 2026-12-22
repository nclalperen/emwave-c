// ============================================================================
// emwave-c: FDTD Core Simulation Engine
// Electromagnetic field updates using Yee grid
// ============================================================================

#include "fdtd_core.h"
#include "config.h"
#include "boundary.h"
#include "sources.h"
#include "materials.h"
#if EMWAVE_ENABLE_PORTS
#include "ports.h"
#endif
#include "config_loader.h"
#include <ctype.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#ifdef _OPENMP
#include <omp.h>
#endif

/* Measured on a busy PC, see fdtd_thread_count() */
#define CELLS_PER_THREAD 25000
#define MAX_AUTO_THREADS 16

static int fdtd_alloc_fail_after = -1;

void fdtd_test_set_alloc_fail_after(int count) {
    fdtd_alloc_fail_after = count;
}

static int fdtd_should_fail_allocation(void) {
    if (fdtd_alloc_fail_after < 0) {
        return 0;
    }
    if (fdtd_alloc_fail_after == 0) {
        return 1;
    }
    fdtd_alloc_fail_after--;
    return 0;
}

static void* fdtd_checked_malloc(size_t size) {
    if (fdtd_should_fail_allocation()) {
        return NULL;
    }
    return malloc(size);
}

static void* fdtd_checked_calloc(size_t count, size_t size) {
    if (fdtd_should_fail_allocation()) {
        return NULL;
    }
    return calloc(count, size);
}

static void fdtd_state_zero(SimulationState* state) {
    if (!state) return;
    memset(state, 0, sizeof(*state));
    state->config = SIM_CONFIG_DEFAULTS;
}

static void fdtd_reset_port_buffers(SimulationState* state) {
    if (!state) {
        return;
    }
#if EMWAVE_ENABLE_PORTS
    for (int p = 0; p < MAX_PORTS; ++p) {
        Port* port = &state->ports[p];
        size_t bytes = (port->n > 0) ? (sizeof(double) * (size_t)port->n) : 0u;
        if (bytes > 0 && port->V) {
            memset(port->V, 0, bytes);
        }
        if (bytes > 0 && port->I) {
            memset(port->I, 0, bytes);
        }
        port->head = 0;
        int span = (port->y1 >= port->y0) ? (port->y1 - port->y0 + 1) : 0;
        if (span < 0) {
            span = 0;
        }
        port->len = span;
        if (!port->V || !port->I || span == 0 || port->n <= 0) {
            port->active = 0;
        } else {
            port->active = 1;
        }
    }
#else
    (void)state;
#endif
}

static int alloc_field_double(int nx, int ny, double*** out_rows, double** out_data) {
    size_t cells = (size_t)nx * (size_t)ny;
    double* data = (double*)fdtd_checked_calloc(cells, sizeof(double));
    if (!data) return 0;
    double** rows = (double**)fdtd_checked_malloc(sizeof(double*) * nx);
    if (!rows) {
        free(data);
        return 0;
    }
    for (int i = 0; i < nx; i++) {
        rows[i] = data + (size_t)i * ny;
    }
    *out_rows = rows;
    *out_data = data;
    return 1;
}

static int alloc_field_uchar(int nx, int ny, unsigned char*** out_rows, unsigned char** out_data) {
    size_t cells = (size_t)nx * (size_t)ny;
    unsigned char* data = (unsigned char*)fdtd_checked_calloc(cells, sizeof(unsigned char));
    if (!data) return 0;
    unsigned char** rows = (unsigned char**)fdtd_checked_malloc(sizeof(unsigned char*) * nx);
    if (!rows) {
        free(data);
        return 0;
    }
    for (int i = 0; i < nx; i++) {
        rows[i] = data + (size_t)i * ny;
    }
    *out_rows = rows;
    *out_data = data;
    return 1;
}

static void free_field_double(double*** rows, double** data) {
    if (*rows) {
        free(*rows);
        *rows = NULL;
    }
    if (*data) {
        free(*data);
        *data = NULL;
    }
}

static void free_field_uchar(unsigned char*** rows, unsigned char** data) {
    if (*rows) {
        free(*rows);
        *rows = NULL;
    }
    if (*data) {
        free(*data);
        *data = NULL;
    }
}

static void fdtd_release_state_resources(SimulationState* state) {
    if (!state) return;

    /* Free any dynamically compiled source expressions */
    sources_shutdown(state->sources);

    free_field_double(&state->Ez, &state->Ez_data);
    free_field_double(&state->Hx, &state->Hx_data);
    free_field_double(&state->Hy, &state->Hy_data);
    free_field_double(&state->Ez_old, &state->Ez_old_data);
    free_field_double(&state->psi_Ezx, &state->psi_Ezx_data);
    free_field_double(&state->psi_Ezy, &state->psi_Ezy_data);
    free_field_double(&state->psi_Hyx, &state->psi_Hyx_data);
    free_field_double(&state->psi_Hxy, &state->psi_Hxy_data);
    free_field_double(&state->epsr, &state->epsr_data);
    free_field_double(&state->sigma_map, &state->sigma_map_data);
    free_field_uchar(&state->tag_grid, &state->tag_grid_data);

#if EMWAVE_ENABLE_PORTS
    ports_free(state->ports);
#endif
    boundary_shutdown(state);

    fdtd_state_zero(state);
}

/* CFL timestep calculation */
double fdtd_compute_dt(double dx, double dy, double cfl_safety) {
    double safety = (cfl_safety > 0.0) ? cfl_safety : CFL_SAFETY_FACTOR;
    return safety / (c0 * sqrt(1.0/(dx*dx) + 1.0/(dy*dy)));
}

/* Initialize simulation state */
SimulationState* fdtd_init(const SimulationConfig* cfg) {
    SimulationState* state = (SimulationState*)fdtd_checked_calloc(1, sizeof(SimulationState));
    if (!state) {
        fprintf(stderr, "Failed to allocate SimulationState\n");
        return NULL;
    }
    fdtd_state_zero(state);

    SimulationConfig local_cfg = cfg ? *cfg : SIM_CONFIG_DEFAULTS;
    config_clamp_to_limits(&local_cfg);
    char errbuf[128];
    if (!config_validate(&local_cfg, errbuf, sizeof(errbuf))) {
        fprintf(stderr, "Invalid configuration: %s\n", errbuf);
        goto fail;
    }

    state->config = local_cfg;
    state->nx = local_cfg.nx;
    state->ny = local_cfg.ny;
    state->lx = local_cfg.lx;
    state->ly = local_cfg.ly;
    state->cfl_safety = local_cfg.cfl_safety;
    state->sweep_points = local_cfg.sweep_points;
    state->sweep_start_hz = local_cfg.sweep_start_hz;
    state->sweep_stop_hz = local_cfg.sweep_stop_hz;
    state->sweep_steps_per_point = local_cfg.sweep_steps_per_point;

    state->dx = state->lx / (double)state->nx;
    state->dy = state->ly / (double)state->ny;
    state->dt = fdtd_compute_dt(state->dx, state->dy, state->cfl_safety);

    state->timestep = 0;
    state->freq = 1e9;

    boundary_init(state);

    int nx = state->nx;
    int ny = state->ny;

    if (nx < 2 || ny < 2) {
        fprintf(stderr, "Grid dimensions too small for simulation (%d x %d)\n", nx, ny);
        goto fail;
    }

    if (!alloc_field_double(nx, ny, &state->Ez, &state->Ez_data) ||
        !alloc_field_double(nx, ny, &state->Hx, &state->Hx_data) ||
        !alloc_field_double(nx, ny, &state->Hy, &state->Hy_data) ||
        !alloc_field_double(nx, ny, &state->Ez_old, &state->Ez_old_data) ||
        !alloc_field_double(nx, ny, &state->psi_Ezx, &state->psi_Ezx_data) ||
        !alloc_field_double(nx, ny, &state->psi_Ezy, &state->psi_Ezy_data) ||
        !alloc_field_double(nx, ny, &state->psi_Hyx, &state->psi_Hyx_data) ||
        !alloc_field_double(nx, ny, &state->psi_Hxy, &state->psi_Hxy_data) ||
        !alloc_field_double(nx, ny, &state->epsr, &state->epsr_data) ||
        !alloc_field_double(nx, ny, &state->sigma_map, &state->sigma_map_data) ||
        !alloc_field_uchar(nx, ny, &state->tag_grid, &state->tag_grid_data)) {
        fprintf(stderr, "Failed to allocate simulation grids\n");
        goto fail;
    }

#if EMWAVE_ENABLE_PORTS
    if (!ports_init(state->ports, state->nx, state->ny)) {
        ports_free(state->ports);
        fprintf(stderr, "Failed to initialize simulation ports\n");
        goto fail;
    }
#endif

    fdtd_clear_fields(state);
    materials_reset_to_defaults(state);
    materials_init(state);
#if EMWAVE_ENABLE_PORTS
    ports_apply_config(state->ports, state->nx, state->ny, &state->config);
#endif
    sources_init(state->sources, state->nx, state->ny, &state->config);
    cpml_apply_preset(state, cpml_get_preset_index(state));
    cpml_zero_psi(state);

    state->step_Ez_absmax = 0.0;

    return state;

fail:
    fdtd_free(state);
    return NULL;
}

/* Free simulation state */
void fdtd_free(SimulationState* state) {
    if (!state) return;

    fdtd_release_state_resources(state);
    free(state);
}

/* Clear all fields to zero */
void fdtd_clear_fields(SimulationState* state) {
    if (!state) return;
    size_t cells = (size_t)state->nx * (size_t)state->ny;
    if (state->Ez_data) memset(state->Ez_data, 0, sizeof(double) * cells);
    if (state->Hx_data) memset(state->Hx_data, 0, sizeof(double) * cells);
    if (state->Hy_data) memset(state->Hy_data, 0, sizeof(double) * cells);
    if (state->Ez_old_data) memset(state->Ez_old_data, 0, sizeof(double) * cells);
    if (state->psi_Ezx_data) memset(state->psi_Ezx_data, 0, sizeof(double) * cells);
    if (state->psi_Ezy_data) memset(state->psi_Ezy_data, 0, sizeof(double) * cells);
    if (state->psi_Hyx_data) memset(state->psi_Hyx_data, 0, sizeof(double) * cells);
    if (state->psi_Hxy_data) memset(state->psi_Hxy_data, 0, sizeof(double) * cells);
    state->step_Ez_absmax = 0.0;
}

/* Reset simulation state */
void fdtd_reset(SimulationState* state) {
    fdtd_clear_fields(state);
    state->timestep = 0;
    cpml_zero_psi(state);
    state->step_Ez_absmax = 0.0;

    /* Reset ports */
    fdtd_reset_port_buffers(state);
}

/* Material property access */
double fdtd_epsilon_at(const SimulationState* state, int i, int j) {
    return EPS0 * state->epsr[i][j];
}

double fdtd_sigma_at(const SimulationState* state, int i, int j) {
    return state->sigma_map[i][j];
}

/* Update grid spacing for frequency */
void fdtd_update_grid_for_freq(SimulationState* state, double freq) {
    double lambda = c0 / freq;
    double delta = lambda / (sqrt(EPSR_MAX_SCENE) * TARGET_CPW);

    if (delta <= 0) delta = BASE_DX;

    double max_delta = BASE_DX * MAX_SCALE_FACTOR;
    if (delta > max_delta) delta = max_delta;

    state->dx = delta;
    state->dy = delta;
    state->dt = fdtd_compute_dt(state->dx, state->dy, state->cfl_safety);
    state->freq = freq;
    cpml_build_coeffs(state);
    cpml_zero_psi(state);
}

/* Everything the row updates need, read once per step. Rows are flat slices of
 * ny cells; the field pointers address the whole grid. */
typedef struct {
    int nx, ny;
    double rdx, rdy;    /* 1/dx, 1/dy */
    double dt_mu;       /* dt/MU0 */
    double dt_eps;      /* dt/EPS0 */
    double *Ez, *Hx, *Hy;
    double *psi_Ezx, *psi_Ezy, *psi_Hyx, *psi_Hxy;
    const double *epsr, *sigma;
    const unsigned char* tag;
    const CpmlState* cpml;  /* NULL when the absorber is off */
} StepContext;

/* Ez in a lossy dielectric, with loss = sigma dt / (2 EPS0):
 *
 *     Ez(new) = ((epsr - loss) Ez + (dt / EPS0) curl H) / (epsr + loss)
 *
 * One division per cell is cheaper than loading stored coefficients, and because
 * the material maps are read afresh every step they can be edited at any time
 * without anything going stale. */

static void update_h_interior(int n, double ch_dx, double ch_dy,
                              const double* restrict ez, const double* restrict ez_next,
                              double* restrict hx, double* restrict hy) {
    for (int j = 0; j < n; j++) {
        hx[j] -= ch_dy * (ez[j + 1] - ez[j]);
        hy[j] += ch_dx * (ez_next[j] - ez[j]);
    }
}

static void update_e_interior(int ny, double ce_dx, double ce_dy, double half_dt_eps,
                              const double* restrict epsr, const double* restrict sigma,
                              const double* restrict hx, const double* restrict hy,
                              const double* restrict hy_prev, double* restrict ez) {
    for (int j = 1; j < ny; j++) {
        double loss = half_dt_eps * sigma[j];
        double curl = ce_dx * (hy[j] - hy_prev[j]) - ce_dy * (hx[j] - hx[j - 1]);
        ez[j] = ((epsr[j] - loss) * ez[j] + curl) / (epsr[j] + loss);
    }
}

/* The absorber replaces a derivative d by d/k + psi. The interior update has
 * already applied d, so the functions below add the rest: (1/k - 1) d + psi. */
static inline double cpml_correction(double k, double b, double c, double d, double* psi) {
    *psi = b * *psi + c * d;
    return (1.0 / k - 1.0) * d + *psi;
}

/* Hx in the layers at the low and high y walls, cells from..to-1 */
static void absorb_hx(const StepContext* ctx, int i, int from, int to) {
    const double* k = ctx->cpml->ky + ctx->ny;  /* H-node half of the arrays */
    const double* b = ctx->cpml->by + ctx->ny;
    const double* c = ctx->cpml->cy + ctx->ny;
    size_t row = (size_t)i * ctx->ny;
    const double* ez = ctx->Ez + row;
    double* restrict hx = ctx->Hx + row;
    double* restrict psi = ctx->psi_Ezy + row;
    for (int j = from; j < to; j++) {
        double d = (ez[j + 1] - ez[j]) * ctx->rdy;
        hx[j] -= ctx->dt_mu * cpml_correction(k[j], b[j], c[j], d, &psi[j]);
    }
}

/* Hy in a row inside the layers at the low and high x walls */
static void absorb_hy(const StepContext* ctx, int i) {
    const double k = ctx->cpml->kx[ctx->nx + i];
    const double b = ctx->cpml->bx[ctx->nx + i];
    const double c = ctx->cpml->cx[ctx->nx + i];
    size_t row = (size_t)i * ctx->ny;
    const double* ez = ctx->Ez + row;
    const double* ez_next = ez + ctx->ny;
    double* restrict hy = ctx->Hy + row;
    double* restrict psi = ctx->psi_Ezx + row;
    for (int j = 0; j < ctx->ny - 1; j++) {
        double d = (ez_next[j] - ez[j]) * ctx->rdx;
        hy[j] += ctx->dt_mu * cpml_correction(k, b, c, d, &psi[j]);
    }
}

/* Ez in the layers at the low and high y walls, cells from..to-1 */
static void absorb_ez_y(const StepContext* ctx, int i, int from, int to) {
    const CpmlState* cpml = ctx->cpml;
    size_t row = (size_t)i * ctx->ny;
    const double* hx = ctx->Hx + row;
    const double* epsr = ctx->epsr + row;
    const double* sigma = ctx->sigma + row;
    double* restrict ez = ctx->Ez + row;
    double* restrict psi = ctx->psi_Hxy + row;
    for (int j = from; j < to; j++) {
        double gain = ctx->dt_eps / (epsr[j] + 0.5 * ctx->dt_eps * sigma[j]);
        double d = (hx[j] - hx[j - 1]) * ctx->rdy;
        ez[j] -= gain * cpml_correction(cpml->ky[j], cpml->by[j], cpml->cy[j], d, &psi[j]);
    }
}

/* Ez in a row inside the layers at the low and high x walls */
static void absorb_ez_x(const StepContext* ctx, int i) {
    const double k = ctx->cpml->kx[i], b = ctx->cpml->bx[i], c = ctx->cpml->cx[i];
    size_t row = (size_t)i * ctx->ny;
    const double* hy = ctx->Hy + row;
    const double* hy_prev = hy - ctx->ny;
    const double* epsr = ctx->epsr + row;
    const double* sigma = ctx->sigma + row;
    double* restrict ez = ctx->Ez + row;
    double* restrict psi = ctx->psi_Hyx + row;
    for (int j = 1; j < ctx->ny; j++) {
        double gain = ctx->dt_eps / (epsr[j] + 0.5 * ctx->dt_eps * sigma[j]);
        double d = (hy[j] - hy_prev[j]) * ctx->rdx;
        ez[j] += gain * cpml_correction(k, b, c, d, &psi[j]);
    }
}

/* Advance Hx and Hy of row i (0 <= i < nx-1) */
static void step_h_row(const StepContext* ctx, int i) {
    const int nx = ctx->nx, ny = ctx->ny;
    size_t row = (size_t)i * ny;
    double* hx = ctx->Hx + row;
    double* hy = ctx->Hy + row;

    update_h_interior(ny - 1, ctx->dt_mu * ctx->rdx, ctx->dt_mu * ctx->rdy,
                      ctx->Ez + row, ctx->Ez + row + ny, hx, hy);
    if (ctx->cpml) {
        /* H nodes sit half a cell past the E nodes, so the layer at the far walls
         * starts one index earlier for them. */
        int thick = ctx->cpml->thickness;
        absorb_hx(ctx, i, 0, thick);
        absorb_hx(ctx, i, ny - 1 - thick, ny - 1);
        if (i < thick || i >= nx - 1 - thick) absorb_hy(ctx, i);
    }

    /* PMC cells: tag 2 clamps H to zero */
    const unsigned char* tag = ctx->tag + row;
    if (memchr(tag, 2, (size_t)ny)) {
        for (int j = 0; j < ny - 1; j++) {
            if (tag[j] == 2) hx[j] = hy[j] = 0.0;
        }
    }
}

/* Advance Ez of row i (1 <= i < nx) and return its largest magnitude */
static double step_e_row(const StepContext* ctx, int i) {
    const int nx = ctx->nx, ny = ctx->ny;
    size_t row = (size_t)i * ny;
    double* ez = ctx->Ez + row;
    const double* hy = ctx->Hy + row;

    update_e_interior(ny, ctx->dt_eps * ctx->rdx, ctx->dt_eps * ctx->rdy, 0.5 * ctx->dt_eps,
                      ctx->epsr + row, ctx->sigma + row,
                      ctx->Hx + row, hy, hy - ny, ez);
    if (ctx->cpml) {
        int thick = ctx->cpml->thickness;
        absorb_ez_y(ctx, i, 1, thick);
        absorb_ez_y(ctx, i, ny - thick, ny);
        if (i < thick || i >= nx - thick) absorb_ez_x(ctx, i);
    }

    /* PEC cells: tag 1 clamps Ez to zero */
    const unsigned char* tag = ctx->tag + row;
    if (memchr(tag, 1, (size_t)ny)) {
        for (int j = 1; j < ny; j++) {
            if (tag[j] == 1) ez[j] = 0.0;
        }
    }

    double absmax = 0.0;
    #if defined(_OPENMP) && !defined(_MSC_VER)
    #pragma omp simd reduction(max:absmax)
    #endif
    for (int j = 1; j < ny; j++) {
        double v = fabs(ez[j]);
        if (v > absmax) absmax = v;
    }
    return absmax;
}

#ifdef _OPENMP
/* OMP_NUM_THREADS holds a valid number, or a list of them such as "8,2". OpenMP
 * ignores anything else, so an empty or invalid value is no choice. */
static int env_sets_threads(void) {
    const char* s = getenv("OMP_NUM_THREADS");
    while (s) {
        char* end;
        long n = strtol(s, &end, 10);
        if (end == s || n <= 0) return 0;
        while (isspace((unsigned char)*end)) end++;
        if (!*end) return 1;
        if (*end != ',') return 0;
        s = end + 1;
    }
    return 0;
}

/* This thread has seen a count that only omp_set_num_threads() can have made. Per
 * thread, because that call also counts only for the thread that makes it. */
static int program_sets_threads = 0;
#pragma omp threadprivate(program_sets_threads)
#endif

/* Threads that a step on this grid uses.
 *
 * Every step ends with all threads waiting for the last one. On a busy PC a thread
 * without a free processor holds the others up for many milliseconds, so more
 * threads than the work needs make a step slower, up to a hundred times. That is
 * also why a quarter of the processors, rounded down, stays free: none of 1 to 3, one
 * of 4 to 7.
 *
 * A number the user chose, by OMP_NUM_THREADS or omp_set_num_threads(), is taken as
 * it is. OpenMP doesn't tell where its number comes from; without a choice it is the
 * number of processors. So a program that sets exactly that number is only understood
 * if an earlier call here saw it set another one. */
int fdtd_thread_count(int nx, int ny) {
#ifdef _OPENMP
    int threads = omp_get_max_threads();
    int processors = omp_get_num_procs();
    if (env_sets_threads()) return threads;
    if (threads != processors) program_sets_threads = 1;
    if (program_sets_threads) return threads;
    int useful = (int)((long long)nx * ny / CELLS_PER_THREAD);
    int limit = processors - processors / 4;
    if (limit > MAX_AUTO_THREADS) limit = MAX_AUTO_THREADS;
    if (useful > limit) useful = limit;
    return useful > 1 ? useful : 1;
#else
    (void)nx; (void)ny;
    return 1;
#endif
}

/* Advance H and then E over the whole grid; returns the largest |Ez|.
 *
 * E in row i only needs H of rows i-1 and i, and H in row i only needs the old E
 * of rows i and i+1, so E can follow one row behind H while the data is still in
 * cache. With several threads, each takes a block of rows and leaves the E update
 * of its first row until all H are done: that row needs the H of the block before,
 * and the block before still needs its old E. */
static double update_fields(const StepContext* ctx) {
    double absmax = 0.0;
    #ifdef _OPENMP
    #pragma omp parallel num_threads(fdtd_thread_count(ctx->nx, ctx->ny)) reduction(max:absmax)
    #endif
    {
        int thread = 0, threads = 1;
        #ifdef _OPENMP
        thread = omp_get_thread_num();
        threads = omp_get_num_threads();
        #endif
        int first = (int)((long long)ctx->nx * thread / threads);
        int end = (int)((long long)ctx->nx * (thread + 1) / threads);

        for (int i = first; i < end; i++) {
            if (i < ctx->nx - 1) step_h_row(ctx, i);
            if (i > first) absmax = fmax(absmax, step_e_row(ctx, i));
        }
        #ifdef _OPENMP
        #pragma omp barrier
        #endif
        if (first > 0 && first < end) absmax = fmax(absmax, step_e_row(ctx, first));
    }
    return absmax;
}

/* Main FDTD step - Update electromagnetic fields by one timestep */
void fdtd_step(SimulationState* state) {
    if (state->nx <= 1 || state->ny <= 1) return;

    int cpml_active = state->cpml.enabled;
    StepContext ctx = {
        .nx = state->nx, .ny = state->ny,
        .rdx = 1.0 / state->dx, .rdy = 1.0 / state->dy,
        .dt_mu = state->dt / MU0, .dt_eps = state->dt / EPS0,
        .Ez = state->Ez_data, .Hx = state->Hx_data, .Hy = state->Hy_data,
        .psi_Ezx = state->psi_Ezx_data, .psi_Ezy = state->psi_Ezy_data,
        .psi_Hyx = state->psi_Hyx_data, .psi_Hxy = state->psi_Hxy_data,
        .epsr = state->epsr_data, .sigma = state->sigma_map_data,
        .tag = state->tag_grid_data,
        .cpml = cpml_active ? &state->cpml : NULL,
    };

    if (!cpml_active) mur_save_edges(state);
    double ez_absmax = update_fields(&ctx);

    /* Apply Mur boundaries if CPML is off */
    if (!cpml_active) {
        apply_mur_boundaries(state);
    }

    /* Inject all active sources */
    inject_all_sources(state);

    double src_absmax = ez_absmax;
    for (int s = 0; s < MAX_SRC; s++) {
        if (!state->sources[s].active) continue;
        for (int di = -2; di <= 2; di++) {
            for (int dj = -2; dj <= 2; dj++) {
                int i_src = state->sources[s].ix + di;
                int j_src = state->sources[s].iy + dj;
                if (i_src > 0 && i_src < state->nx && j_src > 0 && j_src < state->ny) {
                    double abs_val = fabs(state->Ez[i_src][j_src]);
                    if (abs_val > src_absmax) {
                        src_absmax = abs_val;
                    }
                }
            }
        }
    }

    /* Increment timestep counter */
    state->timestep++;
    state->step_Ez_absmax = src_absmax;
}
