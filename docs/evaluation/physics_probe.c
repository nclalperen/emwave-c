/* Reproduces the solver measurements quoted in docs/evaluation/README.md.
 * Not part of the CMake build. From the repository root, after building:
 *
 *   gcc -O2 -fopenmp -Iinclude -Isrc docs/evaluation/physics_probe.c \
 *       build/libemwave_core.a -lm -o /tmp/physics_probe && /tmp/physics_probe
 */
#include "boundary.h"
#include "config_loader.h"
#include "fdtd_core.h"
#include "sources.h"

#include <math.h>
#include <stdio.h>

#define DX 0.0015     /* 1.5 mm cells, the default scene's resolution */
#define N_SMALL 200   /* domain under test */
#define N_REF 700     /* reference domain: its walls are too far away to matter */
#define PROBE 75      /* probe offset from the source, 25 cells from the wall */
#define STEPS 800

enum { MODE_PEC, MODE_MUR, MODE_CPML_SHIPPED, MODE_CPML_CORRECT };

static SimulationState* make_sim(int n) {
    SimulationConfig c = SIM_CONFIG_DEFAULTS;
    c.nx = c.ny = n;
    c.lx = c.ly = n * DX;
    c.material_rect_count = 0;
    c.source_count = 1;
    c.source_configs[0].type = SRC_RICKER;
    c.source_configs[0].freq = 5e9;
    c.source_configs[0].sigma2 = 1.0;
    SimulationState* s = fdtd_init(&c);
    s->sources[0].ix = s->sources[0].iy = n / 2;
    boundary_set_type(s, BOUNDARY_MUR);
    return s;
}

/* Textbook CPML coefficients. They differ from cpml_build_coeffs() in three
 * ways: the exponent is divided by EPS0, sigma_max is derived from the cell
 * size, and E and H are graded at their own half-cell positions. */
typedef struct { double b[N_SMALL], c[N_SMALL]; } Coef;

static void build_coef(Coef* k, double offset, double dt) {
    const double thick = 12.0, alpha_max = 0.05;
    const double sigma_max = 0.8 * 4.0 / (376.73 * DX);
    for (int i = 0; i < N_SMALL; i++) {
        double p = i + offset, r = 0.0;
        if (p < thick) r = (thick - p) / thick;
        else if (p > N_SMALL - 1 - thick) r = (p - (N_SMALL - 1 - thick)) / thick;
        if (r > 1.0) r = 1.0;
        double sigma = sigma_max * r * r * r, alpha = alpha_max * (1.0 - r);
        k->b[i] = r > 0.0 ? exp(-(sigma + alpha) * dt / EPS0) : 1.0;
        k->c[i] = r > 0.0 ? sigma * (k->b[i] - 1.0) / (sigma + alpha) : 0.0;
    }
}

static void step_correct_cpml(SimulationState* s, const Coef* e, const Coef* h) {
    for (int i = 0; i < N_SMALL - 1; i++)
        for (int j = 0; j < N_SMALL - 1; j++) {
            double dy = (s->Ez[i][j + 1] - s->Ez[i][j]) / DX;
            double dx = (s->Ez[i + 1][j] - s->Ez[i][j]) / DX;
            s->psi_Ezy[i][j] = h->b[j] * s->psi_Ezy[i][j] + h->c[j] * dy;
            s->psi_Ezx[i][j] = h->b[i] * s->psi_Ezx[i][j] + h->c[i] * dx;
            s->Hx[i][j] -= s->dt / MU0 * (dy + s->psi_Ezy[i][j]);
            s->Hy[i][j] += s->dt / MU0 * (dx + s->psi_Ezx[i][j]);
        }
    for (int i = 1; i < N_SMALL - 1; i++)
        for (int j = 1; j < N_SMALL - 1; j++) {
            double dx = (s->Hy[i][j] - s->Hy[i - 1][j]) / DX;
            double dy = (s->Hx[i][j] - s->Hx[i][j - 1]) / DX;
            s->psi_Hyx[i][j] = e->b[i] * s->psi_Hyx[i][j] + e->c[i] * dx;
            s->psi_Hxy[i][j] = e->b[j] * s->psi_Hxy[i][j] + e->c[j] * dy;
            s->Ez[i][j] += s->dt / EPS0 * (dx + s->psi_Hyx[i][j] - dy - s->psi_Hxy[i][j]);
        }
    inject_all_sources(s);
    s->timestep++;
}

static void clamp_edges(SimulationState* s) {
    int n = s->nx;
    for (int i = 0; i < n; i++)
        s->Ez[i][0] = s->Ez[i][n - 1] = s->Ez[0][i] = s->Ez[n - 1][i] = 0.0;
}

static void boundary_reflection(void) {
    static double ref[STEPS];
    double peak = 0.0;
    SimulationState* r = make_sim(N_REF);
    for (int t = 0; t < STEPS; t++) {
        fdtd_step(r);
        ref[t] = r->Ez[N_REF / 2][N_REF / 2 + PROBE];
        peak = fmax(peak, fabs(ref[t]));
    }
    fdtd_free(r);

    const char* names[] = {"bare metal wall (no absorber)", "Mur, as shipped",
                           "CPML Default, as shipped", "CPML, correct coefficients"};
    printf("Boundary reflection (peak error / peak signal):\n");
    for (int mode = MODE_PEC; mode <= MODE_CPML_CORRECT; mode++) {
        SimulationState* s = make_sim(N_SMALL);
        Coef e, h;
        build_coef(&e, 0.0, s->dt);
        build_coef(&h, 0.5, s->dt);
        if (mode == MODE_CPML_SHIPPED) {
            boundary_set_type(s, BOUNDARY_CPML);
            cpml_apply_preset(s, 1);
        }
        double err = 0.0;
        for (int t = 0; t < STEPS; t++) {
            if (mode == MODE_CPML_CORRECT) step_correct_cpml(s, &e, &h);
            else fdtd_step(s);
            if (mode == MODE_PEC) clamp_edges(s);
            err = fmax(err, fabs(s->Ez[N_SMALL / 2][N_SMALL / 2 + PROBE] - ref[t]));
        }
        printf("  %-32s %7.1f dB\n", names[mode], 20.0 * log10(err / peak));
        fdtd_free(s);
    }
}

/* TM11 resonance of a square metal box, compared with the analytic frequency. */
static void cavity_accuracy(double epsr) {
    const int n = 127;
    const double exact = c0 / sqrt(epsr) * sqrt(2.0) / (2.0 * (n - 1) * DX);
    SimulationState* s = make_sim(n);
    s->sources[0].active = 0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            s->epsr[i][j] = epsr;
            s->Ez[i][j] = sin(M_PI * i / (n - 1)) * sin(M_PI * j / (n - 1));
        }
    double prev = s->Ez[n / 2][n / 2], first = 0.0, last = 0.0;
    int crossings = 0;
    for (int t = 1; t <= 20 * n; t++) {
        fdtd_step(s);
        clamp_edges(s);
        double v = s->Ez[n / 2][n / 2];
        if (prev < 0.0 && v >= 0.0) {
            last = t - 1 - prev / (v - prev);
            if (crossings++ == 0) first = last;
        }
        prev = v;
    }
    double f = (crossings - 1) / ((last - first) * s->dt);
    printf("  epsr=%.0f: exact %.5f GHz, simulated %.5f GHz (%+.4f%%)\n",
           epsr, exact / 1e9, f / 1e9, 100.0 * (f / exact - 1.0));
    fdtd_free(s);
}

static void sweep_geometry(void) {
    SimulationConfig c = SIM_CONFIG_DEFAULTS;
    if (!config_loader_parse_file("configs/cpw_filter.json", &c, NULL, 0)) return;
    SimulationState* s = fdtd_init(&c);
    for (int k = 0; k < 3; k++) {
        double f = (3.0 + 1.5 * k) * 1e9;
        fdtd_update_grid_for_freq(s, f);
        printf("  sweep at %.1f GHz: domain %.3f m (config says %.3f), source still %.1f GHz\n",
               f / 1e9, s->nx * s->dx, c.lx, s->sources[0].freq / 1e9);
    }
    const Source* src = &s->sources[0];
    printf("  source cell material tag: %d (1 = metal)\n", s->tag_grid[src->ix][src->iy]);
    fdtd_free(s);
}

int main(void) {
    boundary_reflection();
    printf("Interior accuracy (metal cavity, TM11):\n");
    cavity_accuracy(1.0);
    cavity_accuracy(4.0);
    printf("Sweep mode on configs/cpw_filter.json:\n");
    sweep_geometry();
    return 0;
}
