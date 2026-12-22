// Shared by the sweep tests: run a complete sweep and read back its CSV file.

#ifndef EMWAVE_TEST_SWEEP_CSV_H
#define EMWAVE_TEST_SWEEP_CSV_H

#include "app_bootstrap.h"
#include "cli_runner.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

typedef struct {
    double freq, s21, s21_re, s21_im, s11, s11_re, s11_im;
} Row;

/* Returns the number of rows; columns missing from the file read as nan. */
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

/* Phase constant of the TE10 mode in a guide of the given width. */
static double phase_constant(double freq, double epsr, double width) {
    double k = 2.0 * M_PI * freq / c0;
    double kc = M_PI / width;
    return sqrt(epsr * k * k - kc * kc);
}

/* |S11| and |S21| of a dielectric block that fills the guide over a length:
 * multiple reflections between its two faces, in closed form. */
static void dielectric_section(double freq, double epsr, double width, double length,
                               double* s11, double* s21) {
    double b0 = phase_constant(freq, 1.0, width);
    double b1 = phase_constant(freq, epsr, width);
    double r = (b0 - b1) / (b0 + b1);
    double angle = 2.0 * b1 * length;
    double denom = hypot(1.0 - r * r * cos(angle), r * r * sin(angle));
    *s11 = fabs(r) * hypot(1.0 - cos(angle), sin(angle)) / denom;
    *s21 = (1.0 - r * r) / denom;
}

/* Largest difference between a sweep and a dielectric section. */
static double worst_section_error(const Row* rows, int n, double epsr, double width,
                                  double length) {
    double worst = 0.0;
    for (int k = 0; k < n; k++) {
        double s11, s21;
        dielectric_section(rows[k].freq, epsr, width, length, &s11, &s21);
        double error = fmax(fabs(rows[k].s11 - s11), fabs(rows[k].s21 - s21));
        worst = fmax(worst, isnan(rows[k].s11 + rows[k].s21) ? INFINITY : error);
    }
    return worst;
}

#endif /* EMWAVE_TEST_SWEEP_CSV_H */
