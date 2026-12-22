// =============================================================================
// emwave-c: Standard Colormap Test
// Zero is dark, the colour gets brighter towards both ends, and no field colour
// comes close to the block outlines.
// =============================================================================

#include "ui_render.h"

#include <stdio.h>
#include <stdlib.h>

enum { STEPS = 500, DARK_MAX = 40, OUTLINE_MIN_DIFF = 100 };

/* u in [-1, 1]: the field value divided by its largest size. */
static SDL_Color color_at(double u) {
    return ui_render_colormap_color(COLORMAP_CLASSIC, 0.5 + 0.5 * u);
}

static double brightness(SDL_Color c) {
    return 0.2126 * c.r + 0.7152 * c.g + 0.0722 * c.b;
}

static int same_color(SDL_Color a, SDL_Color b) {
    return a.r == b.r && a.g == b.g && a.b == b.b;
}

static int expect_color(const char* name, SDL_Color got, SDL_Color want) {
    if (same_color(got, want)) return 1;
    printf("%s is %d,%d,%d, expected %d,%d,%d\n",
           name, got.r, got.g, got.b, want.r, want.g, want.b);
    return 0;
}

static int zero_is_dark(void) {
    SDL_Color c = color_at(0.0);
    if (c.r <= DARK_MAX && c.g <= DARK_MAX && c.b <= DARK_MAX) return 1;
    printf("Zero is %d,%d,%d, expected at most %d each\n", c.r, c.g, c.b, DARK_MAX);
    return 0;
}

/* Neighbouring steps may round to the same colour, but never to a darker one. */
static int gets_brighter(const char* name, double sign) {
    double prev = brightness(color_at(0.0));
    for (int i = 1; i <= STEPS; ++i) {
        double now = brightness(color_at(sign * i / STEPS));
        if (now < prev) {
            printf("%s gets darker at %d/%d (%.2f after %.2f)\n", name, i, STEPS, now, prev);
            return 0;
        }
        prev = now;
    }
    if (prev <= brightness(color_at(0.0))) {
        printf("%s is not brighter than zero\n", name);
        return 0;
    }
    return 1;
}

static int signs_differ(void) {
    for (int i = 1; i <= STEPS; ++i) {
        SDL_Color plus = color_at((double)i / STEPS);
        for (int j = 1; j <= STEPS; ++j) {
            if (same_color(plus, color_at(-(double)j / STEPS))) {
                printf("+%d/%d and -%d/%d are both %d,%d,%d\n",
                       i, STEPS, j, STEPS, plus.r, plus.g, plus.b);
                return 0;
            }
        }
    }
    return 1;
}

/* At least one channel has to differ clearly, or the outline disappears in the wave. */
static int outline_stands_out(void) {
    SDL_Color o = ui_render_block_outline_color();
    for (int i = -STEPS; i <= STEPS; ++i) {
        SDL_Color c = color_at((double)i / STEPS);
        if (abs(c.r - o.r) < OUTLINE_MIN_DIFF && abs(c.g - o.g) < OUTLINE_MIN_DIFF &&
            abs(c.b - o.b) < OUTLINE_MIN_DIFF) {
            printf("Block outline %d,%d,%d is too close to %d/%d, which is %d,%d,%d\n",
                   o.r, o.g, o.b, i, STEPS, c.r, c.g, c.b);
            return 0;
        }
    }
    return 1;
}

int main(void) {
    int ok = 1;
    ok &= zero_is_dark();
    ok &= gets_brighter("Plus", 1.0);
    ok &= gets_brighter("Minus", -1.0);
    ok &= signs_differ();
    ok &= outline_stands_out();
    ok &= expect_color("Largest plus", color_at(1.0), (SDL_Color){255, 255, 0, 255});
    ok &= expect_color("Largest minus", color_at(-1.0), (SDL_Color){0, 255, 255, 255});
    if (!ok) {
        fprintf(stderr, "Colormap test failed.\n");
        return 1;
    }
    printf("Colormap test passed.\n");
    return 0;
}
