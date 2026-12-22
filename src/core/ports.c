// =============================================================================
// emwave-c: Port sampling and S-parameter instrumentation helpers
// =============================================================================

#include "ports.h"
#include "config.h"
#include "util.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* Allocation helper shared with analysis tests */
extern void* analysis_checked_calloc(size_t count, size_t size);

static const int kPortMinSegmentLen = 2;

static void port_reset(Port* port) {
    if (!port) {
        return;
    }
    port->x = 0;
    port->y0 = 0;
    port->y1 = 0;
    port->len = 0;
    port->n = 0;
    port->head = 0;
    port->active = 0;
    port->V = NULL;
    port->I = NULL;
}

static void port_deactivate(Port* port) {
    if (!port) {
        return;
    }
    if (port->n > 0) {
        size_t bytes = (size_t)port->n * sizeof(double);
        if (port->V) {
            memset(port->V, 0, bytes);
        }
        if (port->I) {
            memset(port->I, 0, bytes);
        }
    }
    port->head = 0;
    port->len = 0;
    port->active = 0;
}

static int choose_port_segment(int ny, int* out_y0, int* out_y1) {
    if (!out_y0 || !out_y1) {
        return 0;
    }
    if (ny < 2) {
        return 0;
    }

    int safe_lo = (ny > 2) ? 1 : 0;
    int safe_hi = (ny > 2) ? ny - 2 : ny - 1;
    if (safe_hi < safe_lo) {
        safe_hi = safe_lo;
    }

    int y0 = util_clamp_int(ny / 4, safe_lo, safe_hi);
    int y1 = util_clamp_int((3 * ny) / 4, y0 + 1, ny - 1);
    if (y1 < y0) {
        y1 = y0;
    }

    int span = y1 - y0 + 1;
    if (span < kPortMinSegmentLen) {
        int deficit = kPortMinSegmentLen - span;
        int grow_lo = (deficit + 1) / 2;
        int grow_hi = deficit / 2;
        y0 = util_clamp_int(y0 - grow_lo, safe_lo, y0);
        y1 = util_clamp_int(y1 + grow_hi, y0, ny - 1);
        span = y1 - y0 + 1;
    }

    if (span < kPortMinSegmentLen) {
        y0 = safe_lo;
        y1 = util_clamp_int(y0 + kPortMinSegmentLen - 1, y0, ny - 1);
        span = y1 - y0 + 1;
    }

    if (span < kPortMinSegmentLen) {
        return 0;
    }

    *out_y0 = y0;
    *out_y1 = y1;
    return 1;
}

/* Initialize ports */
int ports_init(Port* ports, int nx, int ny) {
    int safe_x_lo = 1;
    int safe_x_hi = (nx > 1) ? nx - 2 : 0;

    if (!ports) {
        return 0;
    }

    ports_free(ports);

    if (nx < 2 || ny < 2) {
        fprintf(stderr, "Warning: grid too small for port initialization (%d x %d)\n", nx, ny);
        return 0;
    }

    for (int p = 0; p < MAX_PORTS; p++) {
        int target_x = (p == 0) ? nx / 4 : (3 * nx) / 4;
        int px = util_clamp_int(target_x, safe_x_lo, safe_x_hi);

        int y0 = 0;
        int y1 = 0;
        if (!choose_port_segment(ny, &y0, &y1)) {
            fprintf(stderr, "Warning: Failed to choose port segment for ny=%d\n", ny);
            ports_free(ports);
            return 0;
        }

        int segment_len = y1 - y0 + 1;
        double* vbuf = (double*)analysis_checked_calloc(PORT_SIGNAL_LENGTH, sizeof(double));
        double* ibuf = (double*)analysis_checked_calloc(PORT_SIGNAL_LENGTH, sizeof(double));
        if (!vbuf || !ibuf) {
            free(vbuf);
            free(ibuf);
            fprintf(stderr, "Warning: Failed to allocate port %d buffers\n", p);
            ports_free(ports);
            return 0;
        }
        port_reset(&ports[p]);
        ports[p].x = px;
        ports[p].y0 = y0;
        ports[p].y1 = y1;
        ports[p].len = segment_len;
        ports[p].n = PORT_SIGNAL_LENGTH;
        ports[p].V = vbuf;
        ports[p].I = ibuf;
        ports[p].head = 0;
        ports[p].active = 1;
    }
    return 1;
}

/* Free ports */
void ports_free(Port* ports) {
    if (!ports) {
        return;
    }
    for (int p = 0; p < MAX_PORTS; p++) {
        if (ports[p].V) {
            free(ports[p].V);
        }
        if (ports[p].I) {
            free(ports[p].I);
        }
        port_reset(&ports[p]);
    }
}

void ports_apply_config(Port* ports, int nx, int ny, const SimulationConfig* cfg) {
    if (!ports || !cfg) {
        return;
    }
    if (cfg->port_count <= 0) {
        return;
    }
    int count = cfg->port_count;
    if (count > MAX_PORTS) count = MAX_PORTS;

    for (int p = 0; p < count; ++p) {
        const PortConfigSpec* spec = &cfg->port_configs[p];
        Port* port = &ports[p];
        double x_norm = spec->x;
        if (x_norm < 0.0) x_norm = 0.0;
        if (x_norm > 1.0) x_norm = 1.0;
        double y0_norm = spec->y0;
        double y1_norm = spec->y1;
        if (y0_norm < 0.0) y0_norm = 0.0;
        if (y0_norm > 1.0) y0_norm = 1.0;
        if (y1_norm < 0.0) y1_norm = 0.0;
        if (y1_norm > 1.0) y1_norm = 1.0;
        int px = util_clamp_int((int)(x_norm * (double)(nx - 1)), 1, (nx > 2) ? nx - 2 : 1);
        int y0 = util_clamp_int((int)(y0_norm * (double)(ny - 1)), 0, ny - 1);
        int y1 = util_clamp_int((int)(y1_norm * (double)(ny - 1)), y0, ny - 1);
        port->x = px;
        port->y0 = y0;
        port->y1 = y1;
        port->active = spec->active ? 1 : 0;
        port->len = 0;
    }
}

static int port_prepare_sample_range(const SimulationState* state, Port* port,
                                     int* out_y0, int* out_y1) {
    if (!state || !port || !out_y0 || !out_y1) {
        return 0;
    }
    if (!port->V || !port->I || port->n <= 0) {
        return 0;
    }
    if (!state->Ez || !state->Hy) {
        return 0;
    }
    if (state->nx < 2 || state->ny < kPortMinSegmentLen) {
        return 0;
    }

    int px = port->x;
    int min_px = 1;
    int max_px = (state->nx > 2) ? state->nx - 2 : 0;
    if (max_px < min_px) {
        return 0;
    }

    int clamped_px = util_clamp_int(px, min_px, max_px);
    if (clamped_px != px) {
        port->x = clamped_px;
        px = clamped_px;
    }

    int y0 = util_clamp_int(port->y0, 0, state->ny - 1);
    int y1 = util_clamp_int(port->y1, y0, state->ny - 1);
    if (y1 < y0) {
        int tmp = y0;
        y0 = y1;
        y1 = tmp;
    }

    int span = y1 - y0 + 1;
    if (span < kPortMinSegmentLen) {
        int deficit = kPortMinSegmentLen - span;
        int grow_top = (deficit + 1) / 2;
        int grow_bottom = deficit - grow_top;
        y0 = util_clamp_int(y0 - grow_bottom, 0, state->ny - 1);
        y1 = util_clamp_int(y1 + grow_top, y0, state->ny - 1);
        span = y1 - y0 + 1;
    }

    if (span < kPortMinSegmentLen) {
        return 0;
    }

    if (port->len != span) {
        port->len = span;
    }

    *out_y0 = y0;
    *out_y1 = y1;
    return 1;
}

/* Sample port voltages and currents */
void ports_sample(SimulationState* state, double dx, double dy) {
    if (!state) {
        return;
    }

    for (int p = 0; p < MAX_PORTS; p++) {
        Port* port = &state->ports[p];
        if (!port->active) continue;

        int y0 = 0;
        int y1 = 0;
        if (!port_prepare_sample_range(state, port, &y0, &y1)) {
            if (port->V && port->I) {
                port_deactivate(port);
            }
            continue;
        }

        int px = port->x;

        double Vsum = 0.0;
        double Isum = 0.0;

        for (int yy = y0; yy <= y1; yy++) {
            Vsum += state->Ez[px][yy];
            Isum += state->Hy[px][yy];
        }

        Vsum *= dy;
        Isum *= dx;

        port->V[port->head] = Vsum;
        port->I[port->head] = Isum;
        port->head = (port->head + 1) % port->n;
    }
}

/* ---- S-parameters ---------------------------------------------------------- */

static Phasor phasor_mul(Phasor a, Phasor b) {
    Phasor r = { a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re };
    return r;
}

static Phasor phasor_div(Phasor a, Phasor b) {
    double d = b.re * b.re + b.im * b.im;
    Phasor r = { (a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d };
    return r;
}

static double phasor_abs(Phasor a) {
    return hypot(a.re, a.im);
}

/* The solver's time derivative at angular frequency w: d/dt becomes j times this. */
static double discrete_omega(double w, double dt) {
    return 2.0 * sin(0.5 * w * dt) / dt;
}

/* Find the waveguide around the centre of a port and check that a mode is well
 * defined there. Returns NULL if so, else the reason why not. */
static const char* find_aperture(const SimulationState* state, const Port* port,
                                 PortAperture* out) {
    int x = port->x;
    int centre = (port->y0 + port->y1) / 2;
    if (x < 0 || x + 1 >= state->nx || centre < 0 || centre >= state->ny) {
        return "is outside the grid";
    }
    if (state->tag_grid[x][centre] == 1) {
        return "has its centre inside metal";
    }

    int lower = centre;
    int upper = centre;
    while (lower >= 0 && state->tag_grid[x][lower] != 1) lower--;
    while (upper < state->ny && state->tag_grid[x][upper] != 1) upper++;
    if (lower < 0 || upper >= state->ny) {
        return "is not between two metal walls, so it is not a waveguide port";
    }

    for (int j = lower; j <= upper; j++) {
        if (state->tag_grid[x][j] == 2) {
            return "crosses a PMC region";
        }
        if (state->sigma_map[x][j] != 0.0) {
            return "crosses a lossy material";
        }
        if (state->tag_grid[x][j] != state->tag_grid[x + 1][j] ||
            state->epsr[x][j] != state->epsr[x + 1][j]) {
            return "is where the waveguide changes; move it to a uniform section";
        }
    }

    int layer = state->cpml.enabled ? state->cpml.thickness : 0;
    if (x < layer || x + 1 >= state->nx - layer ||
        lower + 1 < layer || upper - 1 >= state->ny - layer) {
        return "reaches into the absorbing layer at the edge of the grid";
    }

    out->x = x;
    out->y0 = lower + 1;
    out->cells = upper - lower - 1;
    return NULL;
}

/* Fundamental mode of a waveguide cross-section at one frequency, solved on the
 * Yee grid itself so that grid dispersion is included.
 *
 * With Ez = shape[j] * exp(-j*b*i), the solver's update equations become
 *   shape[j+1] - (2 + g - q[j]) * shape[j] + shape[j-1] = 0,  shape = 0 on metal,
 * where q[j] = epsr[j] * (dy * W / c)^2, W is the discrete angular frequency and
 *   g = (2 * sin(b/2) * dy / dx)^2.
 * The fundamental mode has the largest g. For any larger g the pivots of the
 * tridiagonal system are all positive, which gives a bisection for g; solving
 * the system just above that value then gives the shape.
 */
static void solve_mode(const SimulationState* state, const PortAperture* ap,
                       double freq, PortMode* mode, double* pivot) {
    const double* epsr = &state->epsr[ap->x][ap->y0];
    int n = ap->cells;
    double W = discrete_omega(2.0 * M_PI * freq, state->dt);
    double q_unit = MU0 * EPS0 * W * W * state->dy * state->dy;

    double q_max = 0.0;
    for (int j = 0; j < n; j++) q_max = fmax(q_max, q_unit * epsr[j]);

    double lo = q_max - 4.0;
    double hi = q_max;
    for (int iter = 0; iter < 60; iter++) {
        double g = 0.5 * (lo + hi);
        double r = INFINITY;
        for (int j = 0; j < n && r > 0.0; j++) {
            r = 2.0 + g - q_unit * epsr[j] - 1.0 / r;
        }
        if (r > 0.0) hi = g; else lo = g;
    }

    double sine = 0.5 * sqrt(fmax(hi, 0.0)) * state->dx / state->dy;
    mode->phase_per_cell = (sine < 1.0) ? 2.0 * asin(sine) : 0.0;

    double r = INFINITY;
    double rhs = 0.0;
    for (int j = 0; j < n; j++) {
        rhs = 1.0 + rhs / r;
        r = 2.0 + hi - q_unit * epsr[j] - 1.0 / r;
        pivot[j] = r;
        mode->shape[j] = rhs;
    }
    double next = 0.0;
    double peak = 0.0;
    for (int j = n - 1; j >= 0; j--) {
        next = (mode->shape[j] + next) / pivot[j];
        mode->shape[j] = next;
        peak = fmax(peak, next);
    }
    double norm = 0.0;
    for (int j = 0; j < n; j++) {
        mode->shape[j] /= peak;
        norm += mode->shape[j] * mode->shape[j];
    }
    norm = sqrt(norm);
    for (int j = 0; j < n; j++) mode->shape[j] /= norm;
}

int sparam_recorder_init(SParamRecorder* rec, const SimulationState* state,
                         const double* freqs, int count,
                         char* errbuf, size_t errbuf_len) {
    memset(rec, 0, sizeof(*rec));

    for (int p = 0; p < MAX_PORTS; p++) {
        const char* problem = find_aperture(state, &state->ports[p], &rec->ports[p]);
        if (problem) {
            snprintf(errbuf, errbuf_len, "Port %d (column %d) %s", p + 1,
                     state->ports[p].x, problem);
            return 0;
        }
    }
    if (rec->ports[0].x >= rec->ports[1].x) {
        snprintf(errbuf, errbuf_len, "Port 1 must be to the left of port 2");
        return 0;
    }

    size_t cells = (size_t)(rec->ports[0].cells + rec->ports[1].cells);
    rec->count = count;
    rec->freqs = (double*)malloc((size_t)count * sizeof(double));
    rec->modes = (PortMode*)calloc((size_t)(MAX_PORTS * count), sizeof(PortMode));
    rec->shapes = (double*)malloc((size_t)count * cells * sizeof(double));
    double* pivot = (double*)malloc(cells * sizeof(double));
    if (!rec->freqs || !rec->modes || !rec->shapes || !pivot) {
        free(pivot);
        sparam_recorder_free(rec);
        snprintf(errbuf, errbuf_len, "Out of memory");
        return 0;
    }

    memcpy(rec->freqs, freqs, (size_t)count * sizeof(double));
    double* shape = rec->shapes;
    for (int p = 0; p < MAX_PORTS; p++) {
        for (int k = 0; k < count; k++) {
            PortMode* mode = &rec->modes[p * count + k];
            mode->shape = shape;
            shape += rec->ports[p].cells;
            solve_mode(state, &rec->ports[p], freqs[k], mode, pivot);
        }
    }
    free(pivot);
    return 1;
}

void sparam_recorder_sample(SParamRecorder* rec, const SimulationState* state) {
    /* fdtd_step() leaves Ez at timestep*dt and Hy half a step earlier. */
    double t_e = (double)state->timestep * state->dt;
    double t_h = t_e - 0.5 * state->dt;

    for (int k = 0; k < rec->count; k++) {
        double w = 2.0 * M_PI * rec->freqs[k];
        double ce = cos(w * t_e), se = sin(w * t_e);
        double ch = cos(w * t_h), sh = sin(w * t_h);
        for (int p = 0; p < MAX_PORTS; p++) {
            const PortAperture* ap = &rec->ports[p];
            PortMode* mode = &rec->modes[p * rec->count + k];
            const double* ez = &state->Ez[ap->x][ap->y0];
            const double* hy = &state->Hy[ap->x][ap->y0];
            double v = 0.0;
            double i = 0.0;
            for (int j = 0; j < ap->cells; j++) {
                v += mode->shape[j] * ez[j];
                i += mode->shape[j] * hy[j];
            }
            mode->V.re += v * ce;
            mode->V.im -= v * se;
            mode->I.re += i * ch;
            mode->I.im -= i * sh;
        }
    }
}

/* Split a mode into its waves towards +x and -x, scaled to equal power.
 *
 * On the grid V = a + b at column x, and Faraday's law gives the difference
 * between columns x+1 and x from the current between them:
 *   j * W * MU0 * dx * I = a * (exp(-jB) - 1) + b * (exp(jB) - 1)
 * with B the phase per cell. This is the usual a = (V + Z*I)/2 with the
 * impedance and the half-cell offset of the actual grid. */
static void split_waves(const PortMode* mode, double w, const SimulationState* state,
                        Phasor* forward, Phasor* backward) {
    double B = mode->phase_per_cell;
    double x = discrete_omega(w, state->dt) * MU0 * state->dx;
    Phasor step = { cos(B) - 1.0, sin(B) };
    Phasor num = phasor_mul(mode->V, step);
    num.re += x * mode->I.im;
    num.im -= x * mode->I.re;

    double scale = sqrt(sin(B));
    forward->re = num.im / (2.0 * sin(B));
    forward->im = -num.re / (2.0 * sin(B));
    backward->re = (mode->V.re - forward->re) * scale;
    backward->im = (mode->V.im - forward->im) * scale;
    forward->re *= scale;
    forward->im *= scale;
}

SParameters sparam_recorder_result(const SParamRecorder* rec,
                                   const SimulationState* state, int index) {
    SParameters out;
    memset(&out, 0, sizeof(out));
    const PortMode* input = &rec->modes[index];
    const PortMode* output = &rec->modes[rec->count + index];
    if (input->phase_per_cell <= 0.0 || output->phase_per_cell <= 0.0) {
        return out;
    }

    double w = 2.0 * M_PI * rec->freqs[index];
    Phasor a1, b1, a2, b2;
    split_waves(input, w, state, &a1, &b1);
    split_waves(output, w, state, &b2, &a2);
    out.valid = 1;
    out.s11 = phasor_div(b1, a1);
    out.s21 = phasor_div(b2, a1);
    out.far_reflection = phasor_abs(a2) / phasor_abs(b2);
    return out;
}

void sparam_recorder_free(SParamRecorder* rec) {
    if (!rec) return;
    free(rec->freqs);
    free(rec->modes);
    free(rec->shapes);
    memset(rec, 0, sizeof(*rec));
}
