// Physics checks of sweep mode: each test runs a complete sweep of a small
// H-plane waveguide and compares the CSV file it writes with theory.
//
// Scene: WR-90 guide (a = 22.86 mm, cutoff 6.557 GHz) along x, 40 cells wide,
// source at column 20, port 1 at column 60, port 2 at column 340.

#include "app_bootstrap.h"
#include "cli_runner.h"

#include <check.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

enum { COLS = 400, ROWS = 80, WALL_LO = 19, WALL_HI = 59, PORT_1 = 60, PORT_2 = 340 };
static const double WIDTH = 22.86e-3;
static const double CELL = 22.86e-3 / (WALL_HI - WALL_LO);

typedef struct {
    double freq, s21, s21_re, s21_im, s11, s11_re, s11_im;
} Row;

/* Fill cells x0..x1 by y0..y1 (inclusive). Half-cell margins keep the
 * normalized coordinates clear of rounding. */
static void add_rect(SimulationConfig* cfg, int x0, int x1, int y0, int y1,
                     unsigned char tag, double epsr) {
    MaterialRectSpec* r = &cfg->material_rects[cfg->material_rect_count++];
    r->x0 = (x0 + 0.25) / COLS;
    r->x1 = (x1 + 0.75) / COLS;
    r->y0 = (y0 + 0.25) / ROWS;
    r->y1 = (y1 + 0.75) / ROWS;
    r->tag = tag;
    r->epsr = epsr;
    r->sigma = 0.0;
}

static SimulationConfig waveguide(void) {
    SimulationConfig cfg = SIM_CONFIG_DEFAULTS;
    cfg.nx = COLS;
    cfg.ny = ROWS;
    cfg.lx = COLS * CELL;
    cfg.ly = ROWS * CELL;
    cfg.run_mode = SIM_RUN_MODE_SWEEP;
    cfg.sweep_points = 9;
    cfg.sweep_start_hz = 8.2e9;
    cfg.sweep_stop_hz = 12.4e9;
    cfg.sweep_steps_per_point = 10000;

    cfg.material_rect_count = 0;
    add_rect(&cfg, 0, COLS - 1, 0, WALL_LO, 1, 1.0);
    add_rect(&cfg, 0, COLS - 1, WALL_HI, ROWS - 1, 1, 1.0);

    cfg.source_configs[0].x = 20.0 / (COLS - 1);
    cfg.source_configs[0].y = 39.0 / (ROWS - 1);
    cfg.source_configs[0].type = SRC_GAUSS_PULSE;
    cfg.source_configs[0].freq = 10e9;

    cfg.port_count = 2;
    for (int p = 0; p < 2; p++) {
        cfg.port_configs[p].active = 1;
        cfg.port_configs[p].x = ((p ? PORT_2 : PORT_1) + 0.5) / (COLS - 1);
        cfg.port_configs[p].y0 = 30.5 / (ROWS - 1);
        cfg.port_configs[p].y1 = 48.5 / (ROWS - 1);
    }
    return cfg;
}

/* Runs the sweep and reads its CSV file. Returns the number of rows; columns
 * that are missing from the file read as nan. */
static int run_sweep(const SimulationConfig* cfg, Row* rows) {
    SimulationBootstrap bootstrap;
    remove("sweep_s21.csv");
    if (!simulation_bootstrap_with_config(cfg, &bootstrap)) return 0;
    int ok = cli_runner_execute(&bootstrap.config, bootstrap.sim);
    simulation_bootstrap_shutdown(&bootstrap);
    if (!ok) return 0;

    FILE* f = fopen("sweep_s21.csv", "r");
    if (!f) return 0;
    char line[512];
    int count = 0;
    while (count < SWEEP_MAX_POINTS && fgets(line, sizeof(line), f)) {
        double v[7] = { NAN, NAN, NAN, NAN, NAN, NAN, NAN };
        char* p = line;
        for (int c = 0; c < 7; c++) {
            char* end;
            double value = strtod(p, &end);
            if (end == p) break;
            v[c] = value;
            if (*end != ',') break;
            p = end + 1;
        }
        if (isnan(v[0])) continue; /* header */
        Row row = { v[0], v[1], v[2], v[3], v[4], v[5], v[6] };
        rows[count++] = row;
    }
    fclose(f);
    return count;
}

static double phase_constant(double freq, double epsr) {
    double k = 2.0 * M_PI * freq / c0;
    double kc = M_PI / WIDTH;
    return sqrt(epsr * k * k - kc * kc);
}

/* Prints the largest error so that a passing run also shows how close it is. */
static double report(const char* what, double worst) {
    printf("  %-44s %.5f\n", what, worst);
    return worst;
}

static double worst_power_error(const Row* rows, int n) {
    double worst = 0.0;
    for (int k = 0; k < n; k++) {
        worst = fmax(worst, fabs(rows[k].s11 * rows[k].s11 + rows[k].s21 * rows[k].s21 - 1.0));
        if (isnan(rows[k].s11) || isnan(rows[k].s21)) worst = INFINITY;
    }
    return worst;
}

START_TEST(test_empty_waveguide_transmits_everything) {
    SimulationConfig cfg = waveguide();
    Row rows[SWEEP_MAX_POINTS];
    int n = run_sweep(&cfg, rows);
    ck_assert_int_eq(n, cfg.sweep_points);

    double worst_s21 = 0.0, worst_s11 = 0.0, worst_phase = 0.0;
    for (int k = 0; k < n; k++) {
        double angle = phase_constant(rows[k].freq, 1.0) * (PORT_2 - PORT_1) * CELL;
        double re = rows[k].s21_re - cos(angle);
        double im = rows[k].s21_im + sin(angle);
        worst_s21 = fmax(worst_s21, isnan(rows[k].s21) ? INFINITY : fabs(rows[k].s21 - 1.0));
        worst_s11 = fmax(worst_s11, isnan(rows[k].s11) ? INFINITY : rows[k].s11);
        worst_phase = fmax(worst_phase, isnan(re) ? INFINITY : hypot(re, im));
    }
    report("empty guide: worst ||S21| - 1|", worst_s21);
    report("empty guide: worst |S11|", worst_s11);
    report("empty guide: worst |S21 - exp(-j*beta*L)|", worst_phase);
    ck_assert_msg(worst_s21 < 0.02, "|S21| is off by %.4f", worst_s21);
    ck_assert_msg(worst_s11 < 0.02, "|S11| reaches %.4f", worst_s11);
    ck_assert_msg(worst_phase < 0.05, "S21 is off by %.4f with phase", worst_phase);
}
END_TEST

START_TEST(test_lossless_iris_conserves_power) {
    SimulationConfig cfg = waveguide();
    add_rect(&cfg, 200, 201, WALL_LO, 28, 1, 1.0);
    add_rect(&cfg, 200, 201, 50, WALL_HI, 1, 1.0);
    Row rows[SWEEP_MAX_POINTS];
    int n = run_sweep(&cfg, rows);
    ck_assert_int_eq(n, cfg.sweep_points);

    double worst = report("iris: worst ||S11|^2 + |S21|^2 - 1|", worst_power_error(rows, n));
    ck_assert_msg(worst < 0.02, "Power is off by %.4f", worst);
    ck_assert_msg(rows[0].s11 > 0.5, "The iris must reflect (|S11| = %.3f)", rows[0].s11);
}
END_TEST

/* A block of dielectric that fills the guide over a length d: multiple
 * reflections between two interfaces, in closed form. */
START_TEST(test_dielectric_section_matches_theory) {
    enum { FIRST = 190, CELLS = 21 };
    const double epsr = 2.5;
    SimulationConfig cfg = waveguide();
    add_rect(&cfg, FIRST, FIRST + CELLS - 1, WALL_LO + 1, WALL_HI - 1, 0, epsr);
    Row rows[SWEEP_MAX_POINTS];
    int n = run_sweep(&cfg, rows);
    ck_assert_int_eq(n, cfg.sweep_points);

    double worst_s11 = 0.0, worst_s21 = 0.0;
    for (int k = 0; k < n; k++) {
        double b0 = phase_constant(rows[k].freq, 1.0);
        double b1 = phase_constant(rows[k].freq, epsr);
        double r = (b0 - b1) / (b0 + b1);
        double angle = 2.0 * b1 * CELLS * CELL;
        double through = 1.0 - r * r;
        double denom = hypot(1.0 - r * r * cos(angle), r * r * sin(angle));
        double s11 = fabs(r) * hypot(1.0 - cos(angle), sin(angle)) / denom;
        double s21 = through / denom;
        worst_s11 = fmax(worst_s11, isnan(rows[k].s11) ? INFINITY : fabs(rows[k].s11 - s11));
        worst_s21 = fmax(worst_s21, isnan(rows[k].s21) ? INFINITY : fabs(rows[k].s21 - s21));
    }
    report("dielectric section: worst |S11| error", worst_s11);
    report("dielectric section: worst |S21| error", worst_s21);
    report("dielectric section: worst power error", worst_power_error(rows, n));
    ck_assert_msg(worst_s11 < 0.02, "|S11| is off by %.4f", worst_s11);
    ck_assert_msg(worst_s21 < 0.02, "|S21| is off by %.4f", worst_s21);
}
END_TEST

/* With dielectric along the whole guide the mode is no longer a half sine, but
 * the guide is still uniform and must not reflect. */
START_TEST(test_partly_filled_waveguide_transmits_everything) {
    SimulationConfig cfg = waveguide();
    add_rect(&cfg, 0, COLS - 1, 30, 48, 0, 2.4);
    cfg.sweep_start_hz = 6.0e9;
    cfg.sweep_stop_hz = 8.0e9;
    Row rows[SWEEP_MAX_POINTS];
    int n = run_sweep(&cfg, rows);
    ck_assert_int_eq(n, cfg.sweep_points);

    double worst = 0.0;
    for (int k = 0; k < n; k++) {
        double error = fmax(fabs(rows[k].s21 - 1.0), rows[k].s11);
        worst = fmax(worst, isnan(rows[k].s11 + rows[k].s21) ? INFINITY : error);
    }
    report("partly filled guide: worst error", worst);
    ck_assert_msg(worst < 0.02, "S-parameters are off by %.4f", worst);
}
END_TEST

START_TEST(test_result_does_not_depend_on_other_frequencies) {
    SimulationConfig cfg = waveguide();
    add_rect(&cfg, 200, 201, WALL_LO, 28, 1, 1.0);
    add_rect(&cfg, 200, 201, 50, WALL_HI, 1, 1.0);
    cfg.sweep_points = 5;
    cfg.sweep_start_hz = 9.0e9;
    cfg.sweep_stop_hz = 11.0e9;
    Row wide[SWEEP_MAX_POINTS], narrow[SWEEP_MAX_POINTS];
    int n_wide = run_sweep(&cfg, wide);
    cfg.sweep_points = 2;
    cfg.sweep_start_hz = 10.0e9;
    cfg.sweep_stop_hz = 12.0e9;
    int n_narrow = run_sweep(&cfg, narrow);
    ck_assert_int_eq(n_wide, 5);
    ck_assert_int_eq(n_narrow, 2);

    ck_assert_double_eq_tol(wide[2].freq, narrow[0].freq, 1.0);
    double diff = fmax(fabs(wide[2].s21 - narrow[0].s21), fabs(wide[2].s11 - narrow[0].s11));
    if (isnan(wide[2].s11)) diff = INFINITY;
    report("10 GHz in two different sweeps: difference", diff);
    ck_assert_msg(diff < 0.002, "10 GHz gives different results: %.5f", diff);
}
END_TEST

START_TEST(test_unusable_scenes_are_refused) {
    Row rows[SWEEP_MAX_POINTS];

    SimulationConfig open_space = waveguide();
    open_space.material_rect_count = 0;
    ck_assert_int_eq(run_sweep(&open_space, rows), 0);

    SimulationConfig buried_source = waveguide();
    buried_source.source_configs[0].y = 5.0 / (ROWS - 1);
    ck_assert_int_eq(run_sweep(&buried_source, rows), 0);

    SimulationConfig source_between_ports = waveguide();
    source_between_ports.source_configs[0].x = 0.5;
    ck_assert_int_eq(run_sweep(&source_between_ports, rows), 0);
}
END_TEST

int main(void) {
    Suite* s = suite_create("sparameters");
    TCase* tc = tcase_create("waveguide");
    tcase_add_test(tc, test_empty_waveguide_transmits_everything);
    tcase_add_test(tc, test_lossless_iris_conserves_power);
    tcase_add_test(tc, test_dielectric_section_matches_theory);
    tcase_add_test(tc, test_partly_filled_waveguide_transmits_everything);
    tcase_add_test(tc, test_result_does_not_depend_on_other_frequencies);
    tcase_add_test(tc, test_unusable_scenes_are_refused);
    suite_add_tcase(s, tc);
    SRunner* sr = srunner_create(s);
    srunner_run_all(sr, CK_ENV);
    int failed = srunner_ntests_failed(sr);
    srunner_free(sr);
    return failed ? 1 : 0;
}
