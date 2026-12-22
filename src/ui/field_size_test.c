// =============================================================================
// emwave-c: Field Size Test
// The size that sets a view's colour scale follows that view's own field, and
// the strong cells at a source do not decide it.
// =============================================================================

#include "config.h"
#include "fdtd_core.h"
#include "ui_render.h"

#include <math.h>
#include <stdio.h>

static void fill(SimulationState* s, double ez, double hx, double hy) {
    for (int i = 0; i < s->nx; ++i) {
        for (int j = 0; j < s->ny; ++j) {
            s->Ez[i][j] = ez;
            s->Hx[i][j] = hx;
            s->Hy[i][j] = hy;
        }
    }
}

static int expect_size(const char* name, const SimulationState* s, FieldChannel channel, double want) {
    double got = render_field_channel_size(s, channel);
    if (fabs(got - want) <= 0.01 * want) return 1;
    printf("%s: size is %g, expected %g\n", name, got, want);
    return 0;
}

static int each_view_has_its_own_size(SimulationState* s) {
    int ok = 1;
    fill(s, 2.0, -3e-3, 4e-3);
    ok &= expect_size("Ez", s, FIELD_CH_EZ, 2.0);
    ok &= expect_size("|Ez|", s, FIELD_CH_EZ_ABS, 2.0);
    ok &= expect_size("Hx", s, FIELD_CH_HX, 3e-3);
    ok &= expect_size("Hy", s, FIELD_CH_HY, 4e-3);
    ok &= expect_size("|H|", s, FIELD_CH_H_MAG, 5e-3);
    ok &= expect_size("Sx", s, FIELD_CH_SX, 8e-3);
    ok &= expect_size("Sy", s, FIELD_CH_SY, 6e-3);
    ok &= expect_size("|S|", s, FIELD_CH_S_MAG, 10e-3);
    return ok;
}

static int empty_field_has_no_size(SimulationState* s) {
    int ok = 1;
    fill(s, 0.0, 0.0, 0.0);
    for (int c = FIELD_CH_EZ; c <= FIELD_CH_HZ; ++c) {
        ok &= expect_size("Empty field", s, (FieldChannel)c, 0.0);
    }
    return ok;
}

static int most_cells_stay_below(SimulationState* s) {
    double cells = (double)s->nx * s->ny;
    for (int i = 0; i < s->nx; ++i) {
        for (int j = 0; j < s->ny; ++j) s->Hx[i][j] = (i * (double)s->ny + j) / cells;
    }
    return expect_size("Even spread from 0 to 1", s, FIELD_CH_HX, 0.995);
}

static int source_does_not_decide(SimulationState* s) {
    int ok = 1;
    int x = s->nx / 2;
    int y = s->ny / 2;
    fill(s, 0.0, 1.0, 0.0);
    for (int i = x; i < x + 2; ++i) {
        for (int j = y; j < y + 2; ++j) s->Hx[i][j] = 10.0;
    }
    ok &= expect_size("Wave with a source", s, FIELD_CH_HX, 1.0);
    fill(s, 0.0, 0.0, 0.0);
    for (int i = x; i < x + 2; ++i) {
        for (int j = y; j < y + 2; ++j) s->Hx[i][j] = 10.0;
    }
    ok &= expect_size("First steps, only the source", s, FIELD_CH_HX, 0.5);
    return ok;
}

int main(void) {
    SimulationConfig cfg = SIM_CONFIG_DEFAULTS;
    SimulationState* s = fdtd_init(&cfg);
    if (!s) {
        fprintf(stderr, "Could not create a simulation.\n");
        return 1;
    }
    int ok = 1;
    ok &= each_view_has_its_own_size(s);
    ok &= empty_field_has_no_size(s);
    ok &= most_cells_stay_below(s);
    ok &= source_does_not_decide(s);
    fdtd_free(s);
    if (!ok) {
        fprintf(stderr, "Field size test failed.\n");
        return 1;
    }
    printf("Field size test passed.\n");
    return 0;
}
