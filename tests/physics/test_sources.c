/* Sources must add exactly the requested waveform: no scaling, no distortion. */
#include "physics_test.h"

#define N 96

static void test_injected_value(void) {
    SimulationState* sim = make_sim(N, N, 1.5e-3, 1.5e-3);
    Source* src = &sim->sources[0];
    src->type = SRC_CW;
    src->amp = 10.0;
    sim->timestep = 7;
    inject_all_sources(sim);

    double wanted = source_time_value(src, 7, sim->dt);
    check_below("error of the injected value",
                fabs(sim->Ez[src->ix][src->iy] / wanted - 1.0), 1e-12);
    fdtd_free(sim);
}

static void test_linearity(SourceFieldType field, const char* label) {
    SimulationState* one = make_sim(N, N, 1.5e-3, 1.5e-3);
    SimulationState* ten = make_sim(N, N, 1.5e-3, 1.5e-3);
    one->sources[0].field = ten->sources[0].field = field;
    one->sources[0].amp = 1.0;
    ten->sources[0].amp = 10.0;

    double error = 0.0, peak = 0.0;
    for (int t = 0; t < 300; t++) {
        fdtd_step(one);
        fdtd_step(ten);
        for (int n = 0; n < N * N; n++) {
            error = fmax(error, fabs(ten->Ez_data[n] - 10.0 * one->Ez_data[n]));
            peak = fmax(peak, fabs(ten->Ez_data[n]));
        }
    }
    check_below(label, error / peak, 1e-12);
    fdtd_free(one);
    fdtd_free(ten);
}

/* Third harmonic of a strong CW source, relative to the fundamental. */
static void test_third_harmonic(void) {
    const int period = 60;  /* steps per cycle, so the harmonics fall on exact bins */
    const int settle = 40 * period, window = 40 * period;
    SimulationState* sim = make_sim(N, N, 1.5e-3, 1.5e-3);
    Source* src = &sim->sources[0];
    src->type = SRC_CW;
    src->amp = 10.0;
    src->freq = 1.0 / (period * sim->dt);

    Phasor first = {0.0, 0.0}, third = {0.0, 0.0};
    for (int t = 0; t < settle; t++) fdtd_step(sim);
    for (int t = 0; t < window; t++) {
        fdtd_step(sim);
        /* The Hann window suppresses what is left of the switch-on transient. */
        double v = sim->Ez[N / 2][N / 2 + 20] * (1.0 - cos(2.0 * M_PI * t / window));
        double phase = 2.0 * M_PI * t / period;
        phasor_add(&first, v, phase);
        phasor_add(&third, v, 3.0 * phase);
    }
    check_below("third harmonic of a CW source [dBc]", to_db(phasor_abs(third) / phasor_abs(first)), -200.0);
    fdtd_free(sim);
}

int main(void) {
    test_injected_value();
    test_linearity(SRC_FIELD_EZ, "ten times the amplitude, Ez source");
    test_linearity(SRC_FIELD_HX, "ten times the amplitude, Hx source");
    test_third_harmonic();
    return physics_result();
}
