// What a cell is made of, for the Material view, Overlay and the material outlines.
// Plain C, because cell_material_test checks it.
#ifndef EMWAVE_IMGUI_CELL_MATERIAL_H
#define EMWAVE_IMGUI_CELL_MATERIAL_H

#include "config.h"
#include "materials.h"
#include "core/material_library.h"

#include <SDL2/SDL.h>
#include <math.h>

static inline int cell_is_air(const SimulationState* sim, int i, int j) {
    return is_dielectric(sim, i, j) && fabs(sim->epsr[i][j] - 1.0) < 0.05 &&
           sim->sigma_map[i][j] <= SIGMA_BG;
}

/* No line belongs between two such cells. The epsr of metal and magnetic walls means nothing. */
static inline int cells_match(const SimulationState* sim, int i, int j, int k, int l) {
    if (sim->tag_grid[i][j] != sim->tag_grid[k][l]) return 0;
    if (!is_dielectric(sim, i, j)) return 1;
    return fabs(sim->epsr[i][j] - sim->epsr[k][l]) <= 0.1 &&
           cell_is_air(sim, i, j) == cell_is_air(sim, k, l);
}

static inline SDL_Color cell_material_color(const SimulationState* sim, int i, int j) {
    SDL_Color color = {128, 128, 128, 255};  /* nothing in the library comes close */
    const Material* best = NULL;
    if (is_pmc(sim, i, j)) {
        /* As in the field views */
        color.r = 120;
        color.g = 180;
        color.b = 200;
        return color;
    }
    if (is_pec(sim, i, j)) {
        best = material_library_get_by_name("Copper");
    } else if (cell_is_air(sim, i, j)) {
        best = material_library_get_by_name("Air");
    } else {
        double best_diff = 0.75;
        for (int m = 0; m < material_library_get_count(); ++m) {
            const Material* mat = material_library_get_by_index(m);
            double diff = fabs(mat->epsilon_r - sim->epsr[i][j]);
            /* Metals and Air have an epsilon_r of 1 */
            if (mat->epsilon_r > 1.0 && diff < best_diff) {
                best_diff = diff;
                best = mat;
            }
        }
    }
    if (best) {
        color.r = best->color_r;
        color.g = best->color_g;
        color.b = best->color_b;
    }
    return color;
}

#endif
