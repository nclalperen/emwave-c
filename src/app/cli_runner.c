// =============================================================================
// emwave-c: Shared simulation runner implementation
// =============================================================================

#include "cli_runner.h"

#include "analysis.h"
#include "fdtd_core.h"
#include "ports.h"

#include <math.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

static int clamp_progress_interval(int interval) {
    if (interval <= 0) return 50;
    return interval;
}

void simulation_runner_options_from_config(SimulationRunnerOptions* opts, const SimulationConfig* cfg) {
    if (!opts) {
        return;
    }
    memset(opts, 0, sizeof(*opts));
    if (cfg) {
        opts->progress_interval = clamp_progress_interval(cfg->steps_per_frame);
        const char* path = cfg->probe_log_path[0] ? cfg->probe_log_path : "probe.txt";
        strncpy(opts->probe_log_path, path, SIM_PROBE_LOG_PATH_MAX - 1);
        opts->probe_log_path[SIM_PROBE_LOG_PATH_MAX - 1] = '\0';
    } else {
        opts->progress_interval = clamp_progress_interval(STEPS_PER_FRAME);
        strncpy(opts->probe_log_path, "probe.txt", SIM_PROBE_LOG_PATH_MAX - 1);
        opts->probe_log_path[SIM_PROBE_LOG_PATH_MAX - 1] = '\0';
    }
}

void simulation_runner_init(SimulationRunner* runner, const SimulationRunnerOptions* opts) {
    if (!runner) return;
    memset(runner, 0, sizeof(*runner));
    if (opts) {
        runner->options = *opts;
    }
}

void simulation_runner_reset_progress(SimulationRunner* runner, int total_steps) {
    if (!runner) return;
    runner->total_steps = total_steps;
    runner->steps_completed = 0;
}

static void simulation_runner_close_log(SimulationRunner* runner) {
    if (!runner) return;
    if (probe_writer_is_open(&runner->probe_writer)) {
        probe_writer_close(&runner->probe_writer);
    }
    runner->log_open_failed = 0;
}

static void simulation_runner_ensure_log_open(SimulationRunner* runner) {
    if (!runner) return;
    if (probe_writer_is_open(&runner->probe_writer)) {
        return;
    }
    if (!runner->options.probe_log_path[0] || runner->log_open_failed) {
        return;
    }
    if (!probe_writer_open(&runner->probe_writer, runner->options.probe_log_path)) {
        fprintf(stderr, "Failed to open probe log '%s'\n", runner->options.probe_log_path);
        runner->log_open_failed = 1;
    }
}

void simulation_runner_on_step(SimulationRunner* runner, SimulationState* sim, double probe_value, int log_probe) {
    if (!runner || !sim) return;

    if (log_probe) {
        simulation_runner_ensure_log_open(runner);
    } else if (probe_writer_is_open(&runner->probe_writer)) {
        simulation_runner_close_log(runner);
    }

    if (log_probe && probe_writer_is_open(&runner->probe_writer)) {
        probe_writer_append(&runner->probe_writer, sim->timestep, probe_value);
    }

    if (sim->ports_on) {
        ports_sample(sim, sim->dx, sim->dy);
    }

    runner->steps_completed++;
    if (runner->total_steps > 0 && runner->options.progress_interval > 0) {
        if ((runner->steps_completed % runner->options.progress_interval) == 0 ||
            runner->steps_completed == runner->total_steps) {
            double percent = ((double)runner->steps_completed / (double)runner->total_steps) * 100.0;
            fprintf(stderr, "Progress: %d/%d (%.1f%%)\n", runner->steps_completed, runner->total_steps, percent);
        }
    }
}

void simulation_runner_flush(SimulationRunner* runner) {
    if (!runner) return;
    probe_writer_flush(&runner->probe_writer);
}

void simulation_runner_shutdown(SimulationRunner* runner) {
    if (!runner) return;
    simulation_runner_close_log(runner);
}

const char* simulation_runner_probe_path(const SimulationRunner* runner) {
    if (!runner) return NULL;
    return runner->options.probe_log_path;
}

static int determine_fixed_steps(const SimulationConfig* cfg) {
    return (cfg->run_steps > 0) ? cfg->run_steps : SIM_CONFIG_DEFAULTS.run_steps;
}

static int run_fixed_mode(const SimulationConfig* cfg, SimulationState* sim,
                          SimulationRunner* runner, long long* out_steps) {
    int total_steps = determine_fixed_steps(cfg);
    simulation_runner_reset_progress(runner, total_steps);

    int probe_x = sim->nx / 2;
    int probe_y = sim->ny / 2;

    for (int step = 0; step < total_steps; ++step) {
        fdtd_step(sim);
        double probe_val = fdtd_get_Ez(sim, probe_x, probe_y);
        simulation_runner_on_step(runner, sim, probe_val, cfg->enable_probe_log);
    }

    if (out_steps) {
        *out_steps = (long long)total_steps;
    }

    simulation_runner_flush(runner);
    if (cfg->enable_probe_log && runner->options.probe_log_path[0]) {
        fprintf(stderr, "Simulation complete. Probe samples saved to %s\n", runner->options.probe_log_path);
    } else {
        fprintf(stderr, "Simulation complete.\n");
    }
    return 1;
}

/* A sweep run is finished when |Ez| has fallen below this part of its peak and
 * no S-parameter has moved by more than the tolerance over the last fifth of the
 * run. The field level alone would not do: energy exactly at the cutoff of the
 * waveguide hardly moves and lingers for a very long time, without any effect
 * on the frequencies above it. */
#define SWEEP_DECAY_LEVEL 1e-2
#define SWEEP_SETTLE_TOLERANCE 1e-3
/* Warn when more than this comes back from the absorber behind port 2. */
#define SWEEP_MAX_FAR_REFLECTION 0.02

#define SWEEP_CSV_COLUMNS "freq_Hz,s21_mag,s21_re,s21_im,s11_mag,s11_re,s11_im"

static double lerp(double a, double b, double t) {
    return a + (b - a) * t;
}

/* Drive the scene's first active source with one pulse that covers the sweep
 * band and switch the others off. Returns the time at which the pulse is over,
 * or a negative value if the source cannot feed port 1. */
static double setup_sweep_source(SimulationState* sim, double f_start, double f_stop,
                                 int port_x) {
    Source* src = NULL;
    for (int k = 0; k < MAX_SRC; ++k) {
        if (!src && sim->sources[k].active) {
            src = &sim->sources[k];
        } else {
            sim->sources[k].active = 0;
        }
    }
    if (!src) {
        fprintf(stderr, "Error: a sweep needs an active source\n");
        return -1.0;
    }
    if (sim->tag_grid[src->ix][src->iy] != 0) {
        fprintf(stderr, "Error: the source sits inside metal or PMC, so it cannot radiate\n");
        return -1.0;
    }
    if (src->ix + 2 >= port_x) { /* the source footprint reaches 2 cells out */
        fprintf(stderr, "Error: the source must be to the left of port 1\n");
        return -1.0;
    }

    /* Gaussian pulse whose spectrum is 20 dB down at the band edges. Starting
     * 6 widths before its centre makes the switch-on step negligible. */
    double centre = 0.5 * (f_start + f_stop);
    double half_band = fmax(0.5 * (f_stop - f_start), 0.05 * centre);
    src->type = SRC_GAUSS_PULSE;
    src->amp = 1.0;
    src->freq = centre;
    src->tau = 0.3416 / half_band;
    src->t0 = 6.0 * src->tau;
    return 2.0 * src->t0;
}

/* Store the current S-parameters in last[] and return their largest change. */
static double update_sparams(const SParamRecorder* rec, const SimulationState* sim,
                             SParameters* last) {
    double change = 0.0;
    for (int k = 0; k < rec->count; ++k) {
        SParameters s = sparam_recorder_result(rec, sim, k);
        change = fmax(change, hypot(s.s11.re - last[k].s11.re, s.s11.im - last[k].s11.im));
        change = fmax(change, hypot(s.s21.re - last[k].s21.re, s.s21.im - last[k].s21.im));
        last[k] = s;
    }
    return change;
}

/* A field that has blown up leaves infinities or nan in the recorded sums. */
static int recording_is_finite(const SParamRecorder* rec) {
    for (int k = 0; k < MAX_PORTS * rec->count; ++k) {
        const PortMode* m = &rec->modes[k];
        if (!isfinite(m->V.re) || !isfinite(m->V.im) ||
            !isfinite(m->I.re) || !isfinite(m->I.im)) {
            return 0;
        }
    }
    return 1;
}

/* Step until the fields have died down, or up to max_steps with a warning.
 * Leaves the S-parameters in result[] and returns the number of steps taken,
 * or 0 if the simulation is unstable. */
static int run_until_settled(const SimulationConfig* cfg, SimulationState* sim,
                             SimulationRunner* runner, SParamRecorder* rec,
                             double pulse_end, int max_steps, SParameters* result) {
    int period = (int)ceil(1.0 / (cfg->sweep_start_hz * sim->dt));
    int next_check = (int)(pulse_end / sim->dt);
    double peak = 0.0;
    double recent_peak = 0.0;

    for (int step = 1; step <= max_steps; ++step) {
        fdtd_step(sim);
        sparam_recorder_sample(rec, sim);
        double probe_val = fdtd_get_Ez(sim, sim->nx / 2, sim->ny / 2);
        simulation_runner_on_step(runner, sim, probe_val, cfg->enable_probe_log);

        recent_peak = fmax(recent_peak, sim->step_Ez_absmax);
        if (step % period != 0) continue;
        peak = fmax(peak, recent_peak);
        int faded = recent_peak < SWEEP_DECAY_LEVEL * peak;
        recent_peak = 0.0;
        if (step < next_check) continue;
        next_check = step + step / 4;
        if (!recording_is_finite(rec)) break;
        if (update_sparams(rec, sim, result) < SWEEP_SETTLE_TOLERANCE && faded) {
            fprintf(stderr, "Fields died down after %d steps\n", step);
            return step;
        }
    }

    if (!recording_is_finite(rec)) {
        fprintf(stderr, "Error: the fields grew without limit, so there are no results. "
                        "The scene is unstable; check for epsr below 1.\n");
        return 0;
    }
    update_sparams(rec, sim, result);
    fprintf(stderr,
            "Warning: stopped at the limit of %d steps before the fields died down; "
            "the S-parameters are not reliable. Raise sweep_steps_per_point "
            "(--sweep-steps).\n", max_steps);
    return max_steps;
}

static void print_sweep_row(FILE* out, double freq, const SParameters* s) {
    if (!s->valid) {
        fprintf(out, "%.9e,nan,nan,nan,nan,nan,nan\n", freq);
        return;
    }
    fprintf(out, "%.9e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n", freq,
            hypot(s->s21.re, s->s21.im), s->s21.re, s->s21.im,
            hypot(s->s11.re, s->s11.im), s->s11.re, s->s11.im);
}

/* One run with a broadband pulse gives the S-parameters at all sweep points. */
static int run_sweep_mode(const SimulationConfig* cfg, SimulationState* sim,
                          SimulationRunner* runner, long long* out_steps) {
    int points = cfg->sweep_points;
    int max_steps = cfg->sweep_steps_per_point;
    double freqs[SWEEP_MAX_POINTS];
    for (int k = 0; k < points; ++k) {
        double t = (points > 1) ? ((double)k / (double)(points - 1)) : 0.0;
        freqs[k] = lerp(cfg->sweep_start_hz, cfg->sweep_stop_hz, t);
    }

    printf("# " SWEEP_CSV_COLUMNS "\n");
    fflush(stdout);

    fdtd_reset(sim);
    SParamRecorder rec;
    char errbuf[160];
    if (!sparam_recorder_init(&rec, sim, freqs, points, errbuf, sizeof(errbuf))) {
        fprintf(stderr, "Error: %s\n", errbuf);
        return 0;
    }
    double pulse_end = setup_sweep_source(sim, cfg->sweep_start_hz, cfg->sweep_stop_hz,
                                          rec.ports[0].x);
    if (pulse_end < 0.0) {
        sparam_recorder_free(&rec);
        return 0;
    }

    simulation_runner_reset_progress(runner, max_steps);
    runner->options.progress_interval = (max_steps + 19) / 20;
    SParameters result[SWEEP_MAX_POINTS] = {0};
    *out_steps = run_until_settled(cfg, sim, runner, &rec, pulse_end, max_steps, result);
    sparam_recorder_free(&rec);
    simulation_runner_flush(runner);
    if (*out_steps == 0) return 0;

    FILE* sweep_csv = fopen("sweep_s21.csv", "w");
    if (sweep_csv) {
        fprintf(sweep_csv, SWEEP_CSV_COLUMNS "\n");
    }
    int cutoff_points = 0;
    double worst_echo = 0.0;
    for (int k = 0; k < points; ++k) {
        if (result[k].valid) {
            worst_echo = fmax(worst_echo, result[k].far_reflection);
        } else {
            cutoff_points++;
        }
        print_sweep_row(stdout, freqs[k], &result[k]);
        if (sweep_csv) {
            print_sweep_row(sweep_csv, freqs[k], &result[k]);
        }
    }

    if (cutoff_points > 0) {
        fprintf(stderr, "Note: %d of %d frequencies are below the cutoff of the waveguide (nan)\n",
                cutoff_points, points);
    }
    if (worst_echo > SWEEP_MAX_FAR_REFLECTION) {
        fprintf(stderr,
                "Warning: up to %.1f%% of the wave leaving port 2 comes back from the "
                "boundary, which distorts the S-parameters.\n", 100.0 * worst_echo);
    }
    if (sweep_csv) {
        fclose(sweep_csv);
        fprintf(stderr, "Wrote sweep_s21.csv (%d points)\n", points);
    }
    return 1;
}

/* Elapsed real time. clock() would add up the time of every OpenMP thread. */
static double wall_seconds(void) {
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

int cli_runner_execute(const SimulationConfig* config, SimulationState* sim) {
    if (!config || !sim) {
        return 0;
    }

    SimulationRunnerOptions opts;
    simulation_runner_options_from_config(&opts, config);
    SimulationRunner runner;
    simulation_runner_init(&runner, &opts);

    long long steps = 0;
    double t0 = wall_seconds();

    int ok = 0;
    if (config->run_mode == SIM_RUN_MODE_SWEEP) {
        ok = run_sweep_mode(config, sim, &runner, &steps);
    } else {
        ok = run_fixed_mode(config, sim, &runner, &steps);
    }

    double elapsed = wall_seconds() - t0;

    simulation_runner_shutdown(&runner);

    if (config->enable_profile && ok && steps > 0 && elapsed > 0.0) {
        fprintf(stderr, "Profile: %lld steps in %.3f s (%.1f steps/s)\n",
                steps, elapsed, (double)steps / elapsed);
    }
    return ok;
}
