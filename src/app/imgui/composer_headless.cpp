#include "composer_headless.h"

#include "composer.h"
#include "composer_export.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#ifdef _WIN32
#define strcasecmp _stricmp
#endif

HeadlessComposerOpts parse_headless_composer_args(int argc, char** argv) {
    HeadlessComposerOpts headless{};
    for (int i = 1; i < argc; ++i) {
        const char* a = argv[i];
        if (std::strcmp(a, "--composer-headless") == 0) {
            headless.enabled = true;
        } else if (std::strncmp(a, "--ch-format=", 12) == 0) {
            const char* v = a + 12;
            if (strcasecmp(v, "bmp") == 0) headless.fmt = 0;
            else if (strcasecmp(v, "png") == 0) headless.fmt = 1;
            else if (strcasecmp(v, "mp4") == 0) headless.fmt = 2;
            else if (strcasecmp(v, "gif") == 0) headless.fmt = 3;
        } else if (std::strncmp(a, "--ch-fps=", 9) == 0) {
            headless.fps = std::atoi(a + 9);
        } else if (std::strncmp(a, "--ch-frames=", 12) == 0) {
            headless.frames = std::atoi(a + 12);
        } else if (std::strncmp(a, "--ch-output=", 12) == 0) {
            std::snprintf(headless.output_name, sizeof(headless.output_name), "%s", a + 12);
        } else if (std::strncmp(a, "--ch-width=", 11) == 0) {
            headless.res_w = std::atoi(a + 11);
        } else if (std::strncmp(a, "--ch-height=", 12) == 0) {
            headless.res_h = std::atoi(a + 12);
        } else if (std::strncmp(a, "--ch-template=", 14) == 0) {
            const char* v = a + 14;
            if (strcasecmp(v, "blank") == 0) headless.tmpl_idx = 0;
            else if (strcasecmp(v, "field+legend") == 0) headless.tmpl_idx = 1;
            else if (strcasecmp(v, "field+scope") == 0) headless.tmpl_idx = 2;
            else if (strcasecmp(v, "field+fft+legend") == 0) headless.tmpl_idx = 3;
        } else if (std::strncmp(a, "--ch-layout=", 12) == 0) {
            std::snprintf(headless.layout_path, sizeof(headless.layout_path), "%s", a + 12);
            headless.enabled = true;
            headless.tmpl_idx = -2; // signal external layout load
        } else if (std::strcmp(a, "--ch-verbose") == 0) {
            headless.verbose = true;
        }
    }
    if (headless.fmt < 0 || headless.fmt > 3) headless.fmt = 1;
    if (headless.fps <= 0) headless.fps = 30;
    if (headless.frames <= 0) headless.frames = 60;
    if (headless.res_w <= 0) headless.res_w = 1280;
    if (headless.res_h <= 0) headless.res_h = 720;
    if (headless.output_name[0] == '\0') {
        std::snprintf(headless.output_name, sizeof(headless.output_name), "composer_page_1");
    }
    return headless;
}

bool run_headless_composer(UiSession& ui, const HeadlessComposerOpts& headless) {
    AppState& app = ui.app;
    SimulationState* sim = ui.sim;
    RenderContext* render = ui.render;
    ensure_composer_initialized(&app);
    app.composer_headless_verbose = headless.verbose;
    if (headless.tmpl_idx == -2 && headless.layout_path[0]) {
        if (!composer_load_layout_json(&app, headless.layout_path)) {
            ui_log_add(&app, "Headless: failed to load layout '%s'", headless.layout_path);
        }
    } else if (headless.tmpl_idx >= 0) {
        composer_apply_template(&app, app.composer_pages[0], headless.tmpl_idx);
    }
    ComposerPage& hp = app.composer_pages[0];
    hp.output_format = headless.fmt;
    hp.fps = std::clamp(headless.fps, 5, 60);
    hp.frames = std::max(1, headless.frames);
    hp.res_w = headless.res_w;
    hp.res_h = headless.res_h;
    std::snprintf(hp.output_name, sizeof(hp.output_name), "%s", headless.output_name);
    // Log summary for headless runs
    int total_items = 0;
    for (const auto& p : app.composer_pages) total_items += (int)p.items.size();
    if (headless.verbose) {
        std::printf("Headless composer: pages=%zu items=%d fmt=%d fps=%d frames=%d res=%dx%d\n",
                    app.composer_pages.size(),
                    total_items,
                    hp.output_format,
                    hp.fps,
                    hp.frames,
                    hp.res_w,
                    hp.res_h);
    }
    bool ok = true;
    if (hp.frames > 1) {
        ok = export_composer_animation(&app, render, sim, &ui.scope, 0, false);
    } else {
        ok = export_composer_page(&app, render, sim, &ui.scope, 0);
    }
    return ok;
}
