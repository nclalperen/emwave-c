/* How much comes back from the absorbing boundaries.
 *
 * Reflection is measured against the same pulse on a grid padded so far on every
 * side that nothing returns from its walls while the probe is recording. */
#include "physics_test.h"

#define MAX_STEPS 600

typedef struct {
    const char* name;
    int nx, ny;
    int pad;            /* extra cells on each side of the reference grid */
    double dx, dy;
    double retune_hz;   /* if set, call fdtd_update_grid_for_freq() before running */
    double freq;
    int src_x, src_y, probe_x, probe_y;
    int steps;
} Scene;

static const Scene HEAD_ON = {
    "head-on", 200, 200, 125, 1.5e-3, 1.5e-3, 0.0, 5e9, 100, 100, 100, 175, 500};
static const Scene GRAZING = {
    "grazing", 300, 64, 140, 1.5e-3, 1.5e-3, 0.0, 5e9, 30, 32, 270, 45, 600};
static const Scene FLAT_CELLS = {
    "dy = dx/2", 120, 120, 135, 3e-3, 1.5e-3, 0.0, 5e9, 60, 60, 60, 95, 400};
static const Scene RETUNED = {
    "grid changed at runtime", 120, 120, 100, 1.5e-3, 1.5e-3, 4e9, 4e9, 60, 60, 60, 95, 400};

static SimulationState* start_scene(const Scene* sc, int pad) {
    SimulationState* sim = make_sim(sc->nx + 2 * pad, sc->ny + 2 * pad, sc->dx, sc->dy);
    if (sc->retune_hz > 0.0) fdtd_update_grid_for_freq(sim, sc->retune_hz);
    set_source(sim, sc->src_x + pad, sc->src_y + pad, sc->freq);
    return sim;
}

static void record_reference(const Scene* sc, double* out) {
    SimulationState* sim = start_scene(sc, sc->pad);
    for (int t = 0; t < sc->steps; t++) {
        fdtd_step(sim);
        out[t] = sim->Ez[sc->probe_x + sc->pad][sc->probe_y + sc->pad];
    }
    fdtd_free(sim);
}

/* Largest deviation from the reference, relative to the largest signal, in dB.
 * A negative preset selects the Mur boundary. */
static double reflection_db(const Scene* sc, const double* reference, int preset) {
    SimulationState* sim = start_scene(sc, 0);
    if (preset < 0) {
        boundary_set_type(sim, BOUNDARY_MUR);
    } else {
        cpml_apply_preset(sim, preset);
    }
    double error = 0.0, peak = 0.0;
    for (int t = 0; t < sc->steps; t++) {
        fdtd_step(sim);
        error = fmax(error, fabs(sim->Ez[sc->probe_x][sc->probe_y] - reference[t]));
        peak = fmax(peak, fabs(reference[t]));
    }
    fdtd_free(sim);
    return to_db(error / peak);
}

static void test_reflection(void) {
    const Scene* scenes[] = {&HEAD_ON, &GRAZING, &FLAT_CELLS, &RETUNED};
    double reference[MAX_STEPS];
    char label[96];

    for (int k = 0; k < 4; k++) {
        const Scene* sc = scenes[k];
        record_reference(sc, reference);
        for (int preset = 0; preset < 3; preset++) {
            snprintf(label, sizeof(label), "%s reflection [dB], %s",
                     CPML_PRESETS[preset].name, sc->name);
            check_below(label, reflection_db(sc, reference, preset), -60.0);
        }
        /* Mur gave -26.65 dB here before the CPML was corrected; it must not get worse. */
        if (sc == &HEAD_ON) {
            check_below("Mur reflection [dB], head-on",
                        reflection_db(sc, reference, -1), -26.6);
        }
    }
}

static double field_energy(const SimulationState* sim) {
    double sum = 0.0;
    for (int n = 0; n < sim->nx * sim->ny; n++) {
        double e = sim->Ez_data[n], hx = sim->Hx_data[n], hy = sim->Hy_data[n];
        sum += EPS0 * sim->epsr_data[n] * e * e + MU0 * (hx * hx + hy * hy);
    }
    return 0.5 * sum * sim->dx * sim->dy;
}

/* Once the pulse has had time to leave, the box should be empty. A dielectric
 * slab runs into the absorber on two sides, as it does in the default scene. */
static void test_leftover_energy(void) {
    char label[96];
    for (int preset = 0; preset < 3; preset++) {
        SimulationState* sim = make_sim(128, 128, 1.5e-3, 1.5e-3);
        cpml_apply_preset(sim, preset);
        set_source(sim, 64, 64, 5e9);
        for (int i = 0; i < 128; i++)
            for (int j = 80; j < 100; j++) sim->epsr[i][j] = 4.0;

        double peak = 0.0;
        for (int t = 0; t < 3000; t++) {
            fdtd_step(sim);
            if (t % 10 == 0) peak = fmax(peak, field_energy(sim));
        }
        snprintf(label, sizeof(label), "energy left after 3000 steps, %s", CPML_PRESETS[preset].name);
        check_below(label, field_energy(sim) / peak, 1e-6);
        fdtd_free(sim);
    }
}

int main(void) {
    test_reflection();
    test_leftover_energy();
    return physics_result();
}
