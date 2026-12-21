# emwave JSON configuration schema

Every config file consumed by `--config=` is a JSON document with four optional
sections:

```json
{
  "simulation": { ... },
  "materials": [ ... ],
  "sources": [ ... ],
  "ports": [ ... ]
}
```

## `simulation`

All fields are optional; omitted values fall back to the built-in defaults.

| Key | Type | Description |
| --- | --- | --- |
| `nx`, `ny` | integer | Grid cells along X/Y. Clamped to `[SIM_MIN_DIM, SIM_MAX_DIM]`. |
| `lx`, `ly` | number | Physical domain length in meters. |
| `cfl` | number | CFL safety factor between `0` and `1`. |
| `steps_per_frame` | integer | Update cadence for the UI. |
| `sweep_points` | integer | Number of sweep frequencies to evaluate, at most `SWEEP_MAX_POINTS` (201). |
| `sweep_start_hz`, `sweep_stop_hz` | number | Frequency range in Hz. |
| `sweep_steps_per_point` | integer | Most steps a sweep may take. One run serves all sweep frequencies and ends by itself once the fields have died down; a warning is printed if it reaches this limit first. Defaults to 20000. |
| `run_mode` | string | Optional. `"fixed"` (default) or `"sweep"`. |
| `run_steps` | integer | When `run_mode` is `"fixed"`, total steps to run. |
| `enable_profile` | boolean | Enable a brief profiling summary for headless CLI runs. |
| `enable_probe_log` | boolean | Enable writing probe samples to a CSV-like text file. |
| `probe_log_path` | string | Path for probe logging when enabled. Defaults to `"probe.txt"`. |
| `boundary` | string | Optional. `"cpml"` (default) or `"mur"`. |

## `materials`

Array of rectangular regions painted into the Yee grid. Coordinates are unitless
fractions spanning the simulation domain (0.0 → left/bottom boundary, 1.0 → right/top boundary).

Each entry supports the following fields:

| Key | Type | Description |
| --- | --- | --- |
| `type` | string | Optional. `"dielectric"` (default), `"pec"`, or `"pmc"`. |
| `x0`, `y0`, `x1`, `y1` | number | Fractions defining the lower-left and upper-right corners. `x1`/`y1` must be greater than `x0`/`y0`. |
| `epsr` | number | Relative permittivity (dielectric only). Defaults to 1.0. |
| `sigma` | number | Conductivity in S/m (dielectric only). Defaults to 0.0. |

A rectangle is painted onto every cell it touches, and later rectangles overwrite
earlier ones. Dielectric rectangles set `epsr`/`sigma`. PEC rectangles mark cells as
metal and reset their `epsr`/`sigma` to vacuum. PMC rectangles only mark cells.

## `sources`

Array describing the active sources at start-up. Positions are normalized
fractions (0.0 → left/bottom, 1.0 → right/top). A source is only kept 2 cells away
from the edge of the grid. The absorbing layer is wider than that, so place sources
outside it yourself.

  | Key | Type | Description |
  | --- | --- | --- |
  | `type` | string | `"cw"`, `"gaussian"`, `"ricker"`, or `"expr"`. |
  | `field` | string | Optional. Target field: `"ez"` (default), `"hx"`, or `"hy"`. |
  | `x`, `y` | number | Normalized location of the source. |
  | `amp` | number | Source amplitude. Defaults to 1.0. |
  | `freq` | number | Frequency in Hz. Defaults to 1e9. |
  | `sigma2` | number | Spatial variance (controls Gaussian footprint). Defaults to 4.0. |
  | `expr` | string | Optional expression when `type` is `"expr"`. Variables: `t` (seconds), `amp`, `freq`, `pi`. |
  | `active` | boolean | Whether the source is enabled. Defaults to `true`. |

At most `CONFIG_MAX_MATERIAL_RECTS` (16) material rectangles and `MAX_SRC` (4)
sources are loaded. Excess entries are ignored.

## `ports`

Optional array with the two measurement ports for S-parameters, input port first.
Coordinates are normalized fractions (0.0 bottom/left, 1.0 top/right). When
omitted, ports are placed automatically near the quarter and three-quarter points.

| Key | Type | Description |
| --- | --- | --- |
| `active` | boolean | Whether this port is sampled during fixed runs. Defaults to `true`. A sweep always uses both. |
| `x` | number | Normalized horizontal location of the port sample column. |
| `y0`, `y1` | number | Normalized vertical span of the port segment (`y1` > `y0`). In a sweep only its centre matters: the port reaches from there to the metal wall on each side. |

## Sweeps

`--run-mode=sweep` measures the S-parameters of an H-plane waveguide (Ez out of
the plane) between the two ports. It drives the first active source with one
pulse that covers the sweep band, whatever its `type`, `freq` and `amp` say, and
turns the other sources off. The scene must have

- metal (`pec`) walls above and below both ports,
- a uniform, lossless stretch of waveguide at each port,
- the source to the left of port 1, and port 1 to the left of port 2,
- both ports outside the absorbing layer at the edge of the grid.

If one of these is missing, the sweep stops with an error instead of printing
numbers. Standard output is CSV with one row per frequency; everything else goes
to standard error. The same rows are written to `sweep_s21.csv`.

| Column | Meaning |
| --- | --- |
| `freq_Hz` | Frequency |
| `s21_mag`, `s21_re`, `s21_im` | Transmission from port 1 to port 2: magnitude, real and imaginary part |
| `s11_mag`, `s11_re`, `s11_im` | Reflection at port 1: magnitude, real and imaginary part |

Both refer to the fundamental mode of the waveguide. Phases follow `exp(+jwt)` and
are taken at the port columns. Below the cutoff frequency of the waveguide the
values are `nan`. In a waveguide wide enough for higher modes, power that leaves in
those modes is not counted.
