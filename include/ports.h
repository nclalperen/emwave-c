// =============================================================================
// emwave-c: Port sampling and S-parameter instrumentation
// =============================================================================

#ifndef EMWAVE_PORTS_H
#define EMWAVE_PORTS_H

#include "types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Port buffer lifecycle */
int ports_init(Port* ports, int nx, int ny);
void ports_free(Port* ports);
void ports_apply_config(Port* ports, int nx, int ny, const SimulationConfig* cfg);

/* Sample port voltages and currents into circular buffers */
void ports_sample(SimulationState* state, double dx, double dy);

/* ---- S-parameters of a waveguide two-port ------------------------------------
 * Port 0 is the input side, port 1 the output side. Each port is the
 * cross-section of an H-plane waveguide: the cells between the metal walls
 * above and below the port centre. Port voltage and current are the overlap of
 * Ez and Hy with the fundamental mode, Fourier-summed at each frequency while
 * the simulation runs. Phases follow exp(+jwt) and refer to the port columns.
 */
typedef struct { double re, im; } Phasor;

/* One port at one frequency */
typedef struct {
    double phase_per_cell;  /* propagation constant times dx; 0 below cutoff */
    double* shape;          /* mode shape over the aperture, unit norm */
    Phasor V;               /* mode voltage at column x */
    Phasor I;               /* mode current half a cell further along x */
} PortMode;

typedef struct {
    int x;                  /* column */
    int y0;                 /* first cell above the lower wall */
    int cells;              /* number of cells between the walls */
} PortAperture;

typedef struct {
    int count;
    double* freqs;
    PortAperture ports[MAX_PORTS];
    PortMode* modes;        /* count entries for port 0, then for port 1 */
    double* shapes;         /* storage behind PortMode.shape */
} SParamRecorder;

typedef struct {
    int valid;              /* 0 when a port is below cutoff */
    Phasor s11, s21;
    double far_reflection;  /* |wave coming back into port 1| / |wave leaving it| */
} SParameters;

/* Returns 0 and explains why in errbuf if the ports cannot be used. */
int sparam_recorder_init(SParamRecorder* rec, const SimulationState* state,
                         const double* freqs, int count,
                         char* errbuf, size_t errbuf_len);
/* Call once after every fdtd_step(). */
void sparam_recorder_sample(SParamRecorder* rec, const SimulationState* state);
SParameters sparam_recorder_result(const SParamRecorder* rec,
                                   const SimulationState* state, int index);
void sparam_recorder_free(SParamRecorder* rec);

#ifdef __cplusplus
}
#endif

#endif /* EMWAVE_PORTS_H */
