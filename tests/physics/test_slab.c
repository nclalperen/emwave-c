/* Reflection from a dielectric slab against the Fresnel formula.
 *
 * The wave travels along x between two metal walls a distance A apart. Between
 * the cut-off frequencies of the first and third mode only sin(pi*y/A) survives,
 * which is a pair of plane waves crossing at a known angle, so the Fresnel
 * formula for a slab applies exactly. */
#include "physics_test.h"

#define GRID_X 260
#define GRID_Y 80
#define DX 1.5e-3
#define WALL_LO 15
#define WALL_HI 63
#define A ((WALL_HI - WALL_LO) * DX)
#define SOURCE_X 30
#define PROBE_X 90
#define SLAB_X 150
#define SLAB_CELLS 10
#define SLAB_EPSR 4.0
#define STEPS 5000
#define NFREQ 5

static const double CUTOFF_RATIO[NFREQ] = {1.4, 1.55, 1.7, 1.85, 2.0};

static double frequency(int k) {
    return CUTOFF_RATIO[k] * c0 / (2.0 * A);
}

/* Spectrum at the probe, with or without the slab in place. */
static void run_channel(int with_slab, Phasor* spectrum) {
    SimulationState* sim = make_sim(GRID_X, GRID_Y, DX, DX);
    for (int i = 0; i < GRID_X; i++) {
        for (int j = 0; j < GRID_Y; j++) {
            if (j <= WALL_LO || j >= WALL_HI) sim->tag_grid[i][j] = 1;
            else if (with_slab && i >= SLAB_X && i < SLAB_X + SLAB_CELLS) sim->epsr[i][j] = SLAB_EPSR;
        }
    }
    sim->sources[0].type = SRC_GAUSS_PULSE;
    set_source(sim, SOURCE_X, (WALL_LO + WALL_HI) / 2, frequency(NFREQ / 2));

    for (int k = 0; k < NFREQ; k++) spectrum[k].re = spectrum[k].im = 0.0;
    for (int t = 1; t <= STEPS; t++) {
        fdtd_step(sim);
        double v = sim->Ez[PROBE_X][(WALL_LO + WALL_HI) / 2];
        /* The channel rings for a long time at its cut-off frequency. Fading the
         * second half out keeps that tail from leaking into the spectrum. */
        if (t > STEPS / 2) v *= 0.5 * (1.0 + cos(M_PI * (2.0 * t / STEPS - 1.0)));
        for (int k = 0; k < NFREQ; k++) {
            phasor_add(&spectrum[k], v, 2.0 * M_PI * frequency(k) * t * sim->dt);
        }
    }
    fdtd_free(sim);
}

static double fresnel_slab(double freq) {
    double k0 = 2.0 * M_PI * freq / c0, ky = M_PI / A;
    double outside = sqrt(k0 * k0 - ky * ky);
    double inside = sqrt(SLAB_EPSR * k0 * k0 - ky * ky);
    double r = (outside - inside) / (outside + inside);
    /* |r| = sqrt(F / (1 + F)): the sum over all round trips inside the slab */
    double s = sin(inside * SLAB_CELLS * DX);
    double f = 4.0 * r * r * s * s / ((1.0 - r * r) * (1.0 - r * r));
    return sqrt(f / (1.0 + f));
}

int main(void) {
    Phasor incident[NFREQ], total[NFREQ];
    run_channel(0, incident);
    run_channel(1, total);
    for (int k = 0; k < NFREQ; k++) {
        Phasor reflected = {total[k].re - incident[k].re, total[k].im - incident[k].im};
        double measured = phasor_abs(reflected) / phasor_abs(incident[k]);
        double exact = fresnel_slab(frequency(k));
        char label[96];
        snprintf(label, sizeof(label), "slab |r| error [%%] at %.2f GHz (formula %.4f)",
                 frequency(k) / 1e9, exact);
        check_below(label, 100.0 * fabs(measured / exact - 1.0), 1.0);
    }
    return physics_result();
}
