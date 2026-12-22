// =============================================================================
// emwave-c: Cell Material Test
// Air, metal, magnetic wall and a dielectric each have their own colour in the
// Material view, and an outline belongs between any two of them.
// =============================================================================

#include "fdtd_core.h"
#include "../app/imgui/cell_material.h"

#include <stdio.h>
#include <stdlib.h>

enum { AIR, METAL, WALL, EPS4, KINDS, ROW = 10, WIDTH = 4, MIN_DIFF = 40 };

static const char* names[KINDS] = {"Air", "Metal", "Magnetic wall", "Eps 4"};

/* Four stripes side by side, each WIDTH cells wide. */
static int first_column(int kind) {
    return 10 + kind * WIDTH;
}

static void paint(SimulationState* s) {
    materials_reset_to_defaults(s);
    for (int k = 0; k < WIDTH; ++k) {
        for (int j = ROW; j < ROW + 2; ++j) {
            paint_material_at(s, first_column(METAL) + k, j, 1, 0.0);
            paint_material_at(s, first_column(WALL) + k, j, 2, 0.0);
            paint_material_at(s, first_column(EPS4) + k, j, 3, 4.0);
        }
    }
}

static int colors_differ(const SimulationState* s) {
    int ok = 1;
    for (int a = 0; a < KINDS; ++a) {
        for (int b = 0; b < a; ++b) {
            SDL_Color p = cell_material_color(s, first_column(a), ROW);
            SDL_Color q = cell_material_color(s, first_column(b), ROW);
            if (abs(p.r - q.r) < MIN_DIFF && abs(p.g - q.g) < MIN_DIFF && abs(p.b - q.b) < MIN_DIFF) {
                printf("%s %d,%d,%d looks like %s %d,%d,%d\n",
                       names[a], p.r, p.g, p.b, names[b], q.r, q.g, q.b);
                ok = 0;
            }
        }
    }
    return ok;
}

static int has_library_color(const SimulationState* s, int kind, const char* material) {
    const Material* m = material_library_get_by_name(material);
    SDL_Color c = cell_material_color(s, first_column(kind), ROW);
    if (m && c.r == m->color_r && c.g == m->color_g && c.b == m->color_b) return 1;
    printf("%s is %d,%d,%d, expected the colour of %s\n", names[kind], c.r, c.g, c.b, material);
    return 0;
}

/* Lines between the stripes, and none inside one. */
static int lines_only_between(const SimulationState* s) {
    int ok = 1;
    for (int kind = 0; kind < KINDS; ++kind) {
        int x = first_column(kind);
        for (int i = x; i < x + WIDTH; ++i) {
            int border = i == x + WIDTH - 1;
            if (cells_match(s, i, ROW, i + 1, ROW) == border) {
                printf("%s, column %d: %s\n", names[kind], i - x,
                       border ? "no line at its end" : "a line inside");
                ok = 0;
            }
        }
        if (!cells_match(s, x, ROW, x, ROW + 1)) {
            printf("%s: a line between its rows\n", names[kind]);
            ok = 0;
        }
    }
    return ok;
}

int main(void) {
    SimulationConfig cfg = SIM_CONFIG_DEFAULTS;
    SimulationState* s = fdtd_init(&cfg);
    if (!s) {
        fprintf(stderr, "Could not create a simulation.\n");
        return 1;
    }
    paint(s);
    int ok = 1;
    ok &= colors_differ(s);
    ok &= has_library_color(s, AIR, "Air");
    ok &= has_library_color(s, METAL, "Copper");
    ok &= has_library_color(s, EPS4, "FR4");
    ok &= lines_only_between(s);
    fdtd_free(s);
    if (!ok) {
        fprintf(stderr, "Cell material test failed.\n");
        return 1;
    }
    printf("Cell material test passed.\n");
    return 0;
}
