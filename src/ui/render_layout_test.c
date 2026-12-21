// =============================================================================
// emwave-c: Render Layout Regression Test
// =============================================================================

#include "ui_layout.h"

#include <stdio.h>

static int validate_layout(int nx, int ny) {
    RenderLayout layout;
    render_layout_compute(&layout, nx, ny,
                          RENDER_DEFAULT_SCALE,
                          RENDER_DEFAULT_LEFT_PANEL,
                          RENDER_DEFAULT_RIGHT_PANEL,
                          RENDER_DEFAULT_TIMELINE_HEIGHT,
                          RENDER_DEFAULT_MENU_BAR);

    int ok = 1;
    int cb_right = layout.colorbar.x + layout.colorbar.w;
    int cb_bottom = layout.colorbar.y + layout.colorbar.h;
    int props_right = layout.properties_panel.x + layout.properties_panel.w;
    int props_bottom = layout.properties_panel.y + layout.properties_panel.h;
    if (layout.colorbar.x < layout.properties_panel.x ||
        cb_right > props_right ||
        layout.colorbar.y < layout.properties_panel.y ||
        cb_bottom > props_bottom) {
        printf("Colorbar out of bounds for %dx%d (rect %d,%d,%d,%d within props %d,%d,%d,%d)\n",
               nx, ny,
               layout.colorbar.x, layout.colorbar.y,
               layout.colorbar.w, layout.colorbar.h,
               layout.properties_panel.x, layout.properties_panel.y,
               layout.properties_panel.w, layout.properties_panel.h);
        ok = 0;
    }

    int expected_width = layout.toolbox_panel.w + layout.viewport.w + layout.properties_panel.w;
    if (layout.window_w != expected_width) {
        printf("Window width mismatch for %dx%d (got %d, expected %d)\n",
               nx, ny, layout.window_w, expected_width);
        ok = 0;
    }

    int expected_height = layout.menu_bar.h + layout.viewport.h + layout.timeline_panel.h;
    if (layout.window_h != expected_height) {
        printf("Window height mismatch for %dx%d (got %d, expected %d)\n",
               nx, ny, layout.window_h, expected_height);
        ok = 0;
    }

    if (layout.timeline_panel.y != layout.menu_bar.h + layout.viewport.h) {
        printf("Timeline offset mismatch for %dx%d (got %d)\n",
               nx, ny, layout.timeline_panel.y);
        ok = 0;
    }

    int expected_timeline_x = layout.toolbox_panel.w;
    if (layout.timeline_panel.x != expected_timeline_x) {
        printf("Timeline x mismatch for %dx%d (got %d, expected %d)\n",
               nx, ny, layout.timeline_panel.x, expected_timeline_x);
        ok = 0;
    }

    if (layout.timeline_panel.w != layout.viewport.w) {
        printf("Timeline width mismatch for %dx%d (got %d, expected %d)\n",
               nx, ny, layout.timeline_panel.w, layout.viewport.w);
        ok = 0;
    }

    int expected_scope_x = layout.viewport.x + 16;
    if (layout.timeline_scope.x != expected_scope_x) {
        printf("Timeline scope x mismatch for %dx%d (got %d, expected %d)\n",
               nx, ny, layout.timeline_scope.x, expected_scope_x);
        ok = 0;
    }

    int expected_scope_w = layout.viewport.w - 32;
    if (expected_scope_w < 0) expected_scope_w = 0;
    if (expected_scope_w > layout.viewport.w) expected_scope_w = layout.viewport.w;
    if (layout.timeline_scope.w != expected_scope_w) {
        printf("Timeline scope width mismatch for %dx%d (got %d, expected %d)\n",
               nx, ny, layout.timeline_scope.w, expected_scope_w);
        ok = 0;
    }

    return ok;
}

static int validate_material_rect(const char* name, MaterialRectSpec rect,
                                  int x, int y, int w, int h) {
    IntRect r = render_layout_material_rect(&rect, 100, 50, 2);
    if (r.x == x && r.y == y && r.w == w && r.h == h) return 1;
    printf("Material outline '%s' is %d,%d,%d,%d (expected %d,%d,%d,%d)\n",
           name, r.x, r.y, r.w, r.h, x, y, w, h);
    return 0;
}

int main(void) {
    int ok = 1;
    ok &= validate_material_rect("off centre", (MaterialRectSpec){ .x0 = 0.1, .y0 = 0.6, .x1 = 0.255, .y1 = 0.9 },
                                 20, 60, 32, 30);
    ok &= validate_material_rect("corners swapped", (MaterialRectSpec){ .x0 = 0.255, .y0 = 0.9, .x1 = 0.1, .y1 = 0.6 },
                                 20, 60, 32, 30);
    ok &= validate_material_rect("whole grid", (MaterialRectSpec){ .x0 = 0.0, .y0 = 0.0, .x1 = 1.0, .y1 = 1.0 },
                                 0, 0, 200, 100);
    ok &= validate_layout(128, 96);
    ok &= validate_layout(512, 384);
    if (!ok) {
        fprintf(stderr, "Render layout validation failed.\n");
        return 1;
    }
    printf("Render layout validation passed.\n");
    return 0;
}
