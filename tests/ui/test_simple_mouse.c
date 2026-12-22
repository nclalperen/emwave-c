/* The mouse of the simple app must hit what it points at.
 *
 * Draws the app's own frames into a window without a screen, finds in the pixels where a
 * cell is drawn, and puts the mouse there. So the test doesn't know the layout and fails
 * if the drawing and the mouse ever disagree about it. */
#include "app_bootstrap.h"
#include "ui_render.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static RenderContext ctx;
static UIState* ui;
static SimulationState* sim;
static int failures;

static void check(int ok, const char* what, const char* where) {
    if (ok) return;
    printf("FAILED %s: %s\n", where, what);
    failures++;
}

static void stop(const char* what) {
    fprintf(stderr, "%s failed: %s\n", what, SDL_GetError());
    exit(1);
}

static Uint32* draw(int* w, int* h) {
    render_frame(&ctx, sim, ui, NULL, 0.0);
    /* Without the app's scaling, because newer SDL versions leave out the window's border then. */
    SDL_RenderSetLogicalSize(ctx.renderer, 0, 0);
    if (SDL_GetRendererOutputSize(ctx.renderer, w, h) != 0) stop("reading the size");
    Uint32* pixels = (Uint32*)malloc((size_t)*w * (size_t)*h * 4);
    if (!pixels || SDL_RenderReadPixels(ctx.renderer, NULL, SDL_PIXELFORMAT_ARGB8888, pixels, *w * 4) != 0)
        stop("reading the pixels");
    render_frame(&ctx, sim, ui, NULL, 0.0);  /* the mouse needs the scaling back */
    return pixels;
}

/* The middle of a cell in the window: the pixels that change when only that cell changes. */
static SDL_Point find_cell(int i, int j) {
    int w, h, w2, h2;
    unsigned char tag = sim->tag_grid[i][j];
    Uint32* before = draw(&w, &h);
    sim->tag_grid[i][j] = (unsigned char)(tag == 1 ? 0 : 1);
    Uint32* after = draw(&w2, &h2);
    sim->tag_grid[i][j] = tag;
    int x0 = w, y0 = h, x1 = -1, y1 = -1;
    for (int y = 0; y < h; ++y) {
        for (int x = 0; x < w; ++x) {
            if (before[y * w + x] == after[y * w + x]) continue;
            if (x < x0) x0 = x;
            if (x > x1) x1 = x;
            if (y < y0) y0 = y;
            if (y > y1) y1 = y;
        }
    }
    free(before);
    free(after);
    if (x1 < 0) {
        fprintf(stderr, "cell %d,%d is not in the picture\n", i, j);
        exit(1);
    }
    SDL_Point p = {(x0 + x1) / 2, (y0 + y1) / 2};
    return p;
}

/* Through SDL's queue, because SDL scales the position there when the window was resized. */
static void mouse(Uint32 type, SDL_Point p) {
    SDL_Event e;
    memset(&e, 0, sizeof(e));
    e.type = type;
    if (type == SDL_MOUSEMOTION) {
        e.motion.windowID = SDL_GetWindowID(ctx.window);
        e.motion.state = SDL_BUTTON_LMASK;
        e.motion.x = p.x;
        e.motion.y = p.y;
    } else {
        e.button.windowID = SDL_GetWindowID(ctx.window);
        e.button.button = SDL_BUTTON_LEFT;
        e.button.x = p.x;
        e.button.y = p.y;
    }
    if (SDL_PushEvent(&e) != 1) stop("sending the mouse");
    ui_handle_events(ui, sim, NULL);
}

static void click(SDL_Point p) {
    mouse(SDL_MOUSEBUTTONDOWN, p);
    mouse(SDL_MOUSEBUTTONUP, p);
}

static void key(SDL_Keycode sym) {
    SDL_Event e;
    memset(&e, 0, sizeof(e));
    e.type = SDL_KEYDOWN;
    e.key.keysym.sym = sym;
    SDL_PushEvent(&e);
    ui_handle_events(ui, sim, NULL);
}

static int tagged_cells(void) {
    int n = 0;
    for (int i = 0; i < sim->nx; ++i)
        for (int j = 0; j < sim->ny; ++j) n += sim->tag_grid[i][j] != 0;
    return n;
}

/* Exactly one cell is painted, at most `slack` cells away from i,j. */
static int painted_at(int i, int j, int slack) {
    int hits = 0;
    for (int di = -slack; di <= slack; ++di)
        for (int dj = -slack; dj <= slack; ++dj) {
            int x = i + di, y = j + dj;
            if (x >= 0 && y >= 0 && x < sim->nx && y < sim->ny) hits += sim->tag_grid[x][y] == 1;
        }
    return hits == 1 && tagged_cells() == 1;
}

static void clear_paint(void) {
    for (int i = 0; i < sim->nx; ++i)
        for (int j = 0; j < sim->ny; ++j) sim->tag_grid[i][j] = 0;
}

static void check_source(const char* where) {
    Source* s = &sim->sources[0];
    s->active = 1;
    s->ix = 40;
    s->iy = 60;
    SDL_Point from = find_cell(41, 61);  /* the marker's own lines cover its cell */
    SDL_Point to = find_cell(90, 30);

    mouse(SDL_MOUSEBUTTONDOWN, from);
    check(ui->drag_src == 0, "a click on a source doesn't grab it", where);
    mouse(SDL_MOUSEMOTION, to);
    if (s->ix != 90 || s->iy != 30) printf("source at %d,%d instead of 90,30\n", s->ix, s->iy);
    check(s->ix == 90 && s->iy == 30, "the source doesn't follow the pointer", where);
    mouse(SDL_MOUSEBUTTONUP, to);
    check(ui->drag_src == -1, "the source isn't let go", where);

    SDL_Point empty = find_cell(20, 100);
    click(empty);
    check(ui->probe_x == 20 && ui->probe_y == 100, "the probe doesn't go to the click", where);
}

static void check_paint(const char* where, int slack) {
    static const int cells[][2] = {{0, 0}, {1, 1}, {64, 50}, {127, 0}, {0, 127}, {127, 127}};
    ui->paint_mode = 1;
    for (size_t k = 0; k < sizeof(cells) / sizeof(cells[0]); ++k) {
        int i = cells[k][0], j = cells[k][1];
        clear_paint();
        click(find_cell(i, j));
        check(painted_at(i, j, slack), "paint doesn't land under the pointer", where);
    }

    /* A slow stroke reports several positions inside one cell. */
    clear_paint();
    SDL_Point a = find_cell(10, 70), b = find_cell(50, 70);
    mouse(SDL_MOUSEBUTTONDOWN, a);
    for (SDL_Point p = a; p.x <= b.x; ++p.x) mouse(SDL_MOUSEMOTION, p);
    mouse(SDL_MOUSEBUTTONUP, b);
    int painted = 0;
    for (int i = 10; i <= 50; ++i) painted += sim->tag_grid[i][70] == 1;
    if (painted != 41) printf("%d of 41 cells painted\n", painted);
    check(painted == 41 && tagged_cells() == 41, "a slow stroke doesn't paint its line", where);

    /* Coming back to a cell before the button is let go doesn't clear it. */
    clear_paint();
    mouse(SDL_MOUSEBUTTONDOWN, a);
    for (SDL_Point p = a; p.x <= b.x; ++p.x) mouse(SDL_MOUSEMOTION, p);
    for (SDL_Point p = b; p.x >= a.x; --p.x) mouse(SDL_MOUSEMOTION, p);
    mouse(SDL_MOUSEBUTTONUP, a);
    painted = tagged_cells();
    if (painted != 41) printf("%d of 41 cells painted\n", painted);
    check(painted == 41, "a stroke that comes back erases itself", where);

    /* A shaking hand: three pixels on, two back. */
    clear_paint();
    mouse(SDL_MOUSEBUTTONDOWN, a);
    SDL_Point shaky = a;
    for (int k = 0; shaky.x < b.x; ++k) {
        shaky.x += k % 5 < 3 ? 1 : -1;
        mouse(SDL_MOUSEMOTION, shaky);
    }
    mouse(SDL_MOUSEBUTTONUP, shaky);
    painted = tagged_cells();
    if (painted != 41) printf("%d of 41 cells painted\n", painted);
    check(painted == 41, "a shaky stroke has gaps", where);

    /* The next stroke may clear them again. */
    mouse(SDL_MOUSEBUTTONDOWN, a);
    for (SDL_Point p = a; p.x <= b.x; ++p.x) mouse(SDL_MOUSEMOTION, p);
    mouse(SDL_MOUSEBUTTONUP, b);
    check(tagged_cells() == 0, "a second stroke doesn't clear the first", where);

    /* The panels around the field are not the field. */
    clear_paint();
    SDL_Point first = find_cell(0, 0), last = find_cell(127, 127);
    SDL_Point outside[] = {{first.x - 6, first.y + 20}, {first.x + 20, first.y - 6},
                           {last.x + 6, last.y - 20}, {last.x - 20, last.y + 6}};
    for (int k = 0; k < 4; ++k) click(outside[k]);
    check(tagged_cells() == 0, "a click beside the field paints", where);

    ui->paint_mode = 0;
    int probe_x = ui->probe_x, probe_y = ui->probe_y;
    for (int k = 0; k < 4; ++k) click(outside[k]);
    check(ui->probe_x == probe_x && ui->probe_y == probe_y, "a click beside the field moves the probe", where);
}

/* The saved picture is the whole window, as it is on the screen. */
static void check_screenshot(const char* where) {
    static const char* file = "simple_mouse_tests.bmp";
    int w, h, same = 0;
    Uint32* pixels = draw(&w, &h);
    if (!save_screenshot(&ctx, file)) stop("saving the picture");
    int lw, lh;
    SDL_RenderGetLogicalSize(ctx.renderer, &lw, &lh);
    check(lw == ctx.logical_w && lh == ctx.logical_h, "saving a picture changes the scaling", where);
    SDL_Surface* loaded = SDL_LoadBMP(file);
    SDL_Surface* saved = loaded ? SDL_ConvertSurfaceFormat(loaded, SDL_PIXELFORMAT_ARGB8888, 0) : NULL;
    if (!saved) stop("reading the picture");
    if (saved->w == w && saved->h == h) {
        same = 1;
        for (int y = 0; y < h && same; ++y) {
            const Uint32* row = (const Uint32*)((const Uint8*)saved->pixels + (size_t)y * (size_t)saved->pitch);
            for (int x = 0; x < w && same; ++x)
                same = (row[x] & 0xFFFFFF) == (pixels[y * w + x] & 0xFFFFFF);
        }
    }
    check(same, "the saved picture isn't what the window shows", where);
    SDL_FreeSurface(saved);
    SDL_FreeSurface(loaded);
    free(pixels);
    remove(file);
}

/* The values at the top right stay left of the colour bar. Only at a scale of 1. */
static void check_values(const char* where) {
    RenderLayout l;
    render_layout_compute(&l, sim->nx, sim->ny, ui->scale, ui->left_panel_width, ui->right_panel_width,
                          ui->timeline_height, ui->menu_bar_height);
    int w, h, left = 0, over = 0;
    Uint32* without = draw(&w, &h);
    ctx.font = TTF_OpenFont(TEST_FONT, 14);
    if (!ctx.font) stop("the font");
    Uint32* with = draw(&w, &h);
    TTF_CloseFont(ctx.font);
    ctx.font = NULL;
    if (w != l.window_w || h != l.window_h) stop("the size for the values");
    for (int y = l.properties_panel.y; y < l.properties_panel.y + l.properties_panel.h; ++y)
        for (int x = l.properties_panel.x; x < w; ++x) {
            if (without[y * w + x] == with[y * w + x]) continue;
            if (x < l.colorbar.x) left++;
            else over++;
        }
    free(without);
    free(with);
    check(left > 0, "the values aren't drawn", where);
    check(over == 0, "the values run into the colour bar", where);
}

static void check_window(const char* where, int w, int h) {
    if (w > 0) SDL_SetWindowSize(ctx.window, w, h);
    int dw, dh;
    free(draw(&dw, &dh));
    SDL_PumpEvents();
    free(draw(&dw, &dh));
    printf("%s: %dx%d\n", where, dw, dh);
    if (w > 0 && (dw != w || dh != h)) stop("resizing the window");
    check_source(where);
    check_screenshot(where);
    /* In a shrunk window a cell is less than two whole pixels, so its neighbour may be hit. */
    check_paint(where, dw < ctx.logical_w);
}

int main(void) {
    SDL_setenv("SDL_VIDEODRIVER", "dummy", 1);
    if (SDL_Init(SDL_INIT_VIDEO) != 0) stop("SDL_Init");
    if (TTF_Init() != 0) stop("TTF_Init");

    SimulationConfig cfg = SIM_CONFIG_DEFAULTS;
    cfg.nx = 128;
    cfg.ny = 128;
    SimulationBootstrap bootstrap;
    if (!simulation_bootstrap_with_config(&cfg, &bootstrap)) stop("the simulation");
    sim = bootstrap.sim;
    for (int k = 0; k < MAX_SRC; ++k) sim->sources[k].active = 0;
    clear_paint();
    ui = ui_state_init();
    if (!ui) stop("the state");

    RenderLayout layout;
    render_layout_compute(&layout, sim->nx, sim->ny, RENDER_DEFAULT_SCALE, RENDER_DEFAULT_LEFT_PANEL,
                          RENDER_DEFAULT_RIGHT_PANEL, RENDER_DEFAULT_TIMELINE_HEIGHT, RENDER_DEFAULT_MENU_BAR);
    ctx.window = SDL_CreateWindow("test", 0, 0, layout.window_w, layout.window_h, SDL_WINDOW_RESIZABLE);
    if (!ctx.window) stop("the window");
    ctx.renderer = SDL_CreateRenderer(ctx.window, -1, SDL_RENDERER_SOFTWARE);
    if (!ctx.renderer) stop("the renderer");
    ctx.scale = RENDER_DEFAULT_SCALE;
    ctx.logical_w = layout.window_w;
    ctx.logical_h = layout.window_h;
    ui_state_set_layout(ui, ctx.scale, RENDER_DEFAULT_MENU_BAR, RENDER_DEFAULT_TIMELINE_HEIGHT,
                        RENDER_DEFAULT_LEFT_PANEL, RENDER_DEFAULT_RIGHT_PANEL, sim->nx, sim->ny);
    ui_state_sync_with_sim(ui, sim);
    /* The same colours in every frame. */
    ui->hold_color = 1;
    ui->held_vmax = 1.0;

    int w = layout.window_w, h = layout.window_h;
    check_window("start size", 0, 0);
    check_values("start size");
    check_window("twice as large", w * 2, h * 2);
    check_window("wider", w * 2, h);
    check_window("taller", w, h * 2);
    check_window("one and a half times as large", w * 3 / 2, h * 3 / 2);
    check_window("three quarters", w * 3 / 4, h * 3 / 4);
    check_window("back to the start size", w, h);
    key(SDLK_RIGHTBRACKET);
    check_window("wider left panel", 0, 0);

    SDL_DestroyRenderer(ctx.renderer);
    SDL_DestroyWindow(ctx.window);
    ui_state_free(ui);
    simulation_bootstrap_shutdown(&bootstrap);
    TTF_Quit();
    SDL_Quit();
    if (failures) {
        printf("%d checks failed\n", failures);
        return 1;
    }
    printf("The mouse hits what it points at.\n");
    return 0;
}
