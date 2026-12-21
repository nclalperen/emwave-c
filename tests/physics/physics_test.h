/* Shared helpers for the physics tests. */
#ifndef EMWAVE_PHYSICS_TEST_H
#define EMWAVE_PHYSICS_TEST_H

#include "boundary.h"
#include "fdtd_core.h"
#include "sources.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static int physics_failures = 0;

/* Print a measured value next to its limit and record a failure if it is above. */
static inline void check_below(const char* what, double value, double limit) {
    int ok = value < limit;  /* false for NaN */
    printf("%s  %-52s %12.5g  (limit %g)\n", ok ? "ok  " : "FAIL", what, value, limit);
    if (!ok) physics_failures++;
}

static inline double to_db(double ratio) {
    return 20.0 * log10(ratio);
}

/* One bin of a Fourier transform (Visual Studio has no C99 complex numbers). */
typedef struct {
    double re, im;
} Phasor;

static inline void phasor_add(Phasor* p, double value, double phase) {
    p->re += value * cos(phase);
    p->im -= value * sin(phase);
}

static inline double phasor_abs(Phasor p) {
    return sqrt(p.re * p.re + p.im * p.im);
}

/* An empty vacuum grid with one active Ez source and the default CPML. */
static inline SimulationState* make_sim(int nx, int ny, double dx, double dy) {
    SimulationConfig cfg = SIM_CONFIG_DEFAULTS;
    cfg.nx = nx;
    cfg.ny = ny;
    cfg.lx = nx * dx;
    cfg.ly = ny * dy;
    cfg.material_rect_count = 0;
    cfg.source_count = 1;
    cfg.source_configs[0].active = 1;
    cfg.source_configs[0].type = SRC_RICKER;
    cfg.source_configs[0].field = SRC_FIELD_EZ;
    cfg.source_configs[0].amp = 1.0;
    cfg.source_configs[0].freq = 5e9;
    cfg.source_configs[0].sigma2 = 1.0;

    SimulationState* sim = fdtd_init(&cfg);
    if (!sim || sim->nx != nx || sim->ny != ny) {
        fprintf(stderr, "could not create a %d x %d simulation\n", nx, ny);
        exit(1);
    }
    boundary_set_type(sim, BOUNDARY_CPML);
    return sim;
}

static inline void set_source(SimulationState* sim, int ix, int iy, double freq) {
    sim->sources[0].ix = ix;
    sim->sources[0].iy = iy;
    sim->sources[0].freq = freq;
    source_reparam(&sim->sources[0]);
}

static inline int physics_result(void) {
    return physics_failures ? 1 : 0;
}

#endif /* EMWAVE_PHYSICS_TEST_H */
