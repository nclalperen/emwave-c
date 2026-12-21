/* TM11 resonance of a square metal cavity, filled with vacuum or dielectric. */
#include "physics_test.h"

#define GRID 160
#define WALL 16         /* index of the metal wall at the near side */
#define CELLS 126       /* cells between the two walls */
#define DX 1.5e-3

static void test_resonance(double epsr) {
    SimulationState* sim = make_sim(GRID, GRID, DX, DX);
    sim->sources[0].active = 0;

    for (int i = 0; i < GRID; i++) {
        for (int j = 0; j < GRID; j++) {
            int a = i - WALL, b = j - WALL;
            if (a > 0 && a < CELLS && b > 0 && b < CELLS) {
                sim->epsr[i][j] = epsr;
                sim->Ez[i][j] = sin(M_PI * a / CELLS) * sin(M_PI * b / CELLS);
            } else {
                sim->tag_grid[i][j] = 1;
            }
        }
    }

    /* Period from the first and last upward zero crossing at the centre. */
    const int mid = WALL + CELLS / 2;
    double prev = sim->Ez[mid][mid], first = 0.0, last = 0.0;
    int crossings = 0;
    for (int t = 1; t <= 2500; t++) {
        fdtd_step(sim);
        double now = sim->Ez[mid][mid];
        if (prev < 0.0 && now >= 0.0) {
            last = t - 1 - prev / (now - prev);
            if (crossings++ == 0) first = last;
        }
        prev = now;
    }
    double measured = (crossings - 1) / ((last - first) * sim->dt);
    double exact = c0 / sqrt(epsr) * sqrt(2.0) / (2.0 * CELLS * DX);
    fdtd_free(sim);

    char label[96];
    snprintf(label, sizeof(label), "resonance error [%%], epsr = %g", epsr);
    check_below(label, 100.0 * fabs(measured / exact - 1.0), 0.1);
}

int main(void) {
    test_resonance(1.0);
    test_resonance(4.0);
    return physics_result();
}
