#include "simulation_session.h"

#include "sources_panel.h"
#include "viewport.h"

#include "analysis.h"
#include "fdtd_core.h"
#include "config_loader.h"
#include "expr.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <string>

/* Copy the sources. Each simulation owns and frees its compiled formulas, so
 * the copy gets its own instead of sharing the pointer. */
static void clone_sources(Source* dst, const Source* src) {
    for (int k = 0; k < MAX_SRC; ++k) {
        expr_free((ExprProgram*)dst[k].expr_program);
        dst[k] = src[k];
        dst[k].expr_program = nullptr;
        if (!src[k].expr_program) continue;
        char errbuf[128];
        dst[k].expr_program = compile_source_formula(src[k], errbuf, (int)sizeof(errbuf));
    }
}

SimulationState* clone_simulation_state(const SimulationState* src) {
    if (!src) return nullptr;
    SimulationState* dst = fdtd_init(&src->config);
    if (!dst) return nullptr;
    int nxy = src->nx * src->ny;
    auto copy_buf = [](void* dstb, const void* srcb, size_t bytes) {
        if (dstb && srcb && bytes > 0) std::memcpy(dstb, srcb, bytes);
    };
    copy_buf(dst->Ez_data, src->Ez_data, sizeof(double) * nxy);
    copy_buf(dst->Hx_data, src->Hx_data, sizeof(double) * nxy);
    copy_buf(dst->Hy_data, src->Hy_data, sizeof(double) * nxy);
    copy_buf(dst->Ez_old_data, src->Ez_old_data, sizeof(double) * nxy);
    copy_buf(dst->psi_Ezx_data, src->psi_Ezx_data, sizeof(double) * nxy);
    copy_buf(dst->psi_Ezy_data, src->psi_Ezy_data, sizeof(double) * nxy);
    copy_buf(dst->psi_Hyx_data, src->psi_Hyx_data, sizeof(double) * nxy);
    copy_buf(dst->psi_Hxy_data, src->psi_Hxy_data, sizeof(double) * nxy);
    copy_buf(dst->epsr_data, src->epsr_data, sizeof(double) * nxy);
    copy_buf(dst->sigma_map_data, src->sigma_map_data, sizeof(double) * nxy);
    copy_buf(dst->tag_grid_data, src->tag_grid_data, sizeof(unsigned char) * nxy);
    dst->timestep = src->timestep;
    dst->dx = src->dx;
    dst->dy = src->dy;
    dst->dt = src->dt;
    dst->freq = src->freq;
    dst->step_Ez_absmax = src->step_Ez_absmax;
    dst->ports_on = src->ports_on;
    clone_sources(dst->sources, src->sources);
    for (int i = 0; i < MAX_PORTS; ++i) {
        dst->ports[i].active = src->ports[i].active;
        dst->ports[i].head = src->ports[i].head;
        dst->ports[i].n = src->ports[i].n;
        dst->ports[i].len = src->ports[i].len;
        dst->ports[i].x = src->ports[i].x;
        dst->ports[i].y0 = src->ports[i].y0;
        dst->ports[i].y1 = src->ports[i].y1;
        copy_buf(dst->ports[i].V, src->ports[i].V, sizeof(double) * src->ports[i].n);
        copy_buf(dst->ports[i].I, src->ports[i].I, sizeof(double) * src->ports[i].n);
    }
    // CPML buffers
    copy_buf(dst->cpml.kx, src->cpml.kx, sizeof(double) * dst->cpml.kx_capacity);
    copy_buf(dst->cpml.bx, src->cpml.bx, sizeof(double) * dst->cpml.kx_capacity);
    copy_buf(dst->cpml.cx, src->cpml.cx, sizeof(double) * dst->cpml.kx_capacity);
    copy_buf(dst->cpml.ky, src->cpml.ky, sizeof(double) * dst->cpml.ky_capacity);
    copy_buf(dst->cpml.by, src->cpml.by, sizeof(double) * dst->cpml.ky_capacity);
    copy_buf(dst->cpml.cy, src->cpml.cy, sizeof(double) * dst->cpml.ky_capacity);
    dst->cpml.enabled = src->cpml.enabled;
    dst->cpml.thickness = src->cpml.thickness;
    dst->cpml.preset_idx = src->cpml.preset_idx;
    dst->cpml.sigma_max = src->cpml.sigma_max;
    dst->cpml.kappa_max = src->cpml.kappa_max;
    dst->cpml.alpha_max = src->cpml.alpha_max;
    dst->cpml.boundary_type = src->cpml.boundary_type;
    return dst;
}

static bool rebootstrap_simulation(const SimulationConfig* cfg,
                                   SimulationBootstrap* bootstrap,
                                   SimulationState** sim_out,
                                   Scope* scope,
                                   int scale) {
    if (!cfg || !bootstrap || !sim_out || !scope) return false;

    simulation_bootstrap_shutdown(bootstrap);

    if (!simulation_bootstrap_with_config(cfg, bootstrap)) {
        std::fprintf(stderr, "Failed to reinitialise simulation from wizard configuration\n");
        return false;
    }

    *sim_out = bootstrap->sim;

    scope_free(scope);
    if (!scope_init(scope, (*sim_out)->nx * scale)) {
        std::fprintf(stderr, "Failed to initialise oscilloscope after rebootstrap\n");
        simulation_bootstrap_shutdown(bootstrap);
        *sim_out = NULL;
        return false;
    }

    return true;
}

static void sync_sim_to_wizard_config(SimulationState* sim, WizardState* wizard) {
    if (!sim || !wizard) return;

    int nx = sim->nx;
    int ny = sim->ny;
    double nx1 = (nx > 1) ? (double)(nx - 1) : 1.0;
    double ny1 = (ny > 1) ? (double)(ny - 1) : 1.0;

    int max_src = wizard->cfg.source_count;
    if (max_src < 0) max_src = 0;
    if (max_src > MAX_SRC) max_src = MAX_SRC;

    for (int i = 0; i < max_src; ++i) {
        const Source& s = sim->sources[i];
        SourceConfigSpec* spec = &wizard->cfg.source_configs[i];
        spec->active = s.active ? 1 : 0;
        spec->x = (double)s.ix / nx1;
        spec->y = (double)s.iy / ny1;
        spec->type = s.type;
        spec->field = s.field;
        spec->amp = s.amp;
        spec->freq = s.freq;
        spec->sigma2 = s.sigma2;
        /* Expr text is not round-tripped here; leave cfg.expr as-is. */
    }
}

/* Distances and areas are places and sizes on one grid; on another they mean nothing. */
static void clear_measured(AppState& app) {
    app.measurements.distances.clear();
    app.measurements.areas.clear();
    app.current_area.vertices.clear();
    app.ruler_first_point_set = false;
}

/* Resets every viewport to the default zoom and sizes the window to the grid. */
static void fit_window_to_grid(UiSession& ui) {
    for (int i = 0; i < 4; ++i) {
        reset_view_transform(&ui.app.viewports[i], ui.render, ui.sim, &ui.scale, kDefaultViewportZoom);
    }
    ui.width = std::max(ui.sim->nx * ui.scale, kMinWindowWidth);
    ui.height = std::max(ui.sim->ny * ui.scale, kMinWindowHeight);
    SDL_SetWindowSize(ui.render->window, ui.width, ui.height);
    ui.app.window_width = ui.width;
    ui.app.window_height = ui.height;
}

/* From the working folder, else next to the program or up to four folders above it. */
static std::string find_scene_path(const char* name) {
    namespace fs = std::filesystem;
    const std::string relative = std::string("configs/") + name;
    std::error_code ec;
    if (fs::exists(relative, ec)) return relative;
    if (char* base = SDL_GetBasePath()) {
        fs::path dir = fs::u8path(base).parent_path();
        SDL_free(base);
        for (int depth = 0; depth < 5; ++depth) {
            const fs::path candidate = dir / relative;
            if (fs::exists(candidate, ec)) {
                try {
                    return candidate.string();
                } catch (const std::exception&) {
                    break;  // the loader cannot open a path outside Windows' own character set
                }
            }
            if (dir == dir.parent_path()) break;
            dir = dir.parent_path();
        }
    }
    return relative;
}

void load_preset(UiSession& ui, const char* name) {
    AppState& app = ui.app;
    SimulationConfig cfg = SIM_CONFIG_DEFAULTS;
    char errbuf[256];
    std::string path = find_scene_path(name);
    if (!config_loader_parse_file(path.c_str(), &cfg, errbuf, sizeof(errbuf))) {
        ui_log_add(&app, "Failed to parse: %s", name);
        return;
    }
    if (!rebootstrap_simulation(&cfg, &ui.bootstrap, &ui.sim, &ui.scope, ui.scale)) {
        ui_log_add(&app, "Failed to load: %s", name);
        return;
    }
    wizard_init_from_config(ui.wizard, &cfg);
    clear_measured(app);
    fit_window_to_grid(ui);

    // Reset visualization scaling
    for (ColorScale& scale : ui.color_scales) scale = ColorScale();
    ui.scope_vmax = 1.0;
    ui.auto_rescale = true;
    ui.hold_color = false;
    ui.hold_scope = false;

    ui_log_add(&app, "Loaded: %s", name);
}

void save_configuration(UiSession& ui) {
    AppState& app = ui.app;
    WizardState& wizard = ui.wizard;
    SimulationState* sim = ui.sim;
    sync_sim_to_wizard_config(sim, &wizard);
    const char* save_path = "configs/saved_config.json";
    if (save_config_json(save_path, &wizard.cfg)) {
        ui_log_add(&app, "Configuration saved: %s", save_path);
    } else {
        ui_log_add(&app, "Failed to save configuration");
    }
}

void handle_rebootstrap_request(UiSession& ui) {
    AppState& app = ui.app;
    if (!app.request_rebootstrap) return;
    const char* restart_msg =
        (app.rebootstrap_message[0] != '\0') ? app.rebootstrap_message : "Rebooted simulation";
    const int nx = ui.sim->nx, ny = ui.sim->ny;
    const double lx = ui.sim->lx, ly = ui.sim->ly;
    if (rebootstrap_simulation(&ui.wizard.cfg, &ui.bootstrap, &ui.sim, &ui.scope, ui.scale)) {
        if (ui.sim->nx != nx || ui.sim->ny != ny || ui.sim->lx != lx || ui.sim->ly != ly) clear_measured(app);
        fit_window_to_grid(ui);
        reapply_all_sources(ui.sim, &ui.wizard);
        ui_log_add(&app, "%s", restart_msg);
    } else {
        ui_log_add(&app, "Failed to rebootstrap simulation");
    }
    app.request_rebootstrap = false;
    app.rebootstrap_message[0] = '\0';
}

void step_simulation(UiSession& ui) {
    SimulationState* sim = ui.sim;
    if (ui.paused) return;
    for (int s = 0; s < ui.steps_per_frame; ++s) {
        fdtd_step(sim);
        int px = sim->nx / 2;
        int py = sim->ny / 2;
        double probe_val = fdtd_get_Ez(sim, px, py);
        scope_push(&ui.scope, probe_val);
    }
}

void update_frame_timing(UiSession& ui) {
    AppState& app = ui.app;
    Uint64 now = SDL_GetPerformanceCounter();
    double dt = (double)(now - ui.prev_counter) / (double)SDL_GetPerformanceFrequency();
    ui.prev_counter = now;
    double fps_inst = (dt > 0.0) ? (1.0 / dt) : 0.0;
    if (ui.fps_avg == 0.0) ui.fps_avg = fps_inst;
    else ui.fps_avg = 0.9 * ui.fps_avg + 0.1 * fps_inst;
    if (app.hud_zoom_timer > 0.0f) {
        app.hud_zoom_timer = std::max(0.0f, app.hud_zoom_timer - (float)dt);
    }
    if (app.hud_pan_timer > 0.0f) {
        app.hud_pan_timer = std::max(0.0f, app.hud_pan_timer - (float)dt);
    }
}

/* Before light has had the time to cross the field, it is still nearly empty and its size says little. */
static bool wave_has_crossed(const SimulationState* sim) {
    return sim->timestep * sim->dt >= std::hypot(sim->lx, sim->ly) / c0;
}

/* Keeps the colour scale of every view on screen, as the keys A, H, J and L ask. */
static void update_view_scales(UiSession& ui) {
    const bool crossed = wave_has_crossed(ui.sim);
    const bool follow = !ui.hold_color && (ui.auto_rescale || ui.hold_scope);  // A and J
    bool on_screen[VIEWPORT_VIZ_S_MAG + 1] = {};
    for (const ViewportInstance& vp : ui.app.viewports) {
        if (vp.valid && viz_has_scale(vp.viz_mode)) on_screen[viz_scale_view(vp.viz_mode)] = true;
    }
    for (int viz = 0; viz <= VIEWPORT_VIZ_S_MAG; ++viz) {
        ColorScale& scale = ui.color_scales[viz];
        if (!on_screen[viz]) {
            if (follow || !scale.settled) scale = ColorScale();  // out of date by the time the view is shown again
            continue;
        }
        const double size = render_field_channel_size(ui.sim, (FieldChannel)viz);
        if (scale.vmax <= 0.0) {
            scale.vmax = size;
        } else if (follow) {
            scale.vmax += 0.1 * (size - scale.vmax);
        } else if (ui.hold_color || !scale.settled) {
            scale.vmax = std::max(scale.vmax, size);  // H, and L as long as the wave still spreads
        }
        scale.settled = crossed || (!follow && scale.settled);
    }
}

void update_display_scales(UiSession& ui) {
    update_view_scales(ui);

    // Scope amplitude (use absolute max over buffer)
    double scope_absmax = 0.0;
    if (ui.scope.y && ui.scope.n > 0) {
        bool first = true;
        for (int i = 0; i < ui.scope.n; ++i) {
            double v = std::fabs(ui.scope.y[i]);
            if (first || v > scope_absmax) {
                scope_absmax = v;
                first = false;
            }
        }
    }

    bool scope_autop = ui.auto_rescale || ui.hold_color;
    if (!ui.hold_scope && scope_autop && scope_absmax > 0.0) {
        const double alpha_scope = 0.1;
        if (ui.scope_vmax <= 0.0) {
            ui.scope_vmax = scope_absmax;
        } else {
            ui.scope_vmax =
                (1.0 - alpha_scope) * ui.scope_vmax + alpha_scope * scope_absmax;
        }
    } else if (ui.hold_scope && scope_absmax > ui.scope_vmax) {
        ui.scope_vmax = scope_absmax;
    }
}
