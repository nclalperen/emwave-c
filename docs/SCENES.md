# Example scenes

emwave-c ships with a few JSON scenes under `configs/`. The solver is 2D with Ez
out of the plane, so what it can represent is an H-plane rectangular waveguide seen
from above: metal walls at the top and bottom of the picture, the wave running from
left to right. The height of the real waveguide does not matter as long as nothing
in it changes with height.

Run a sweep of a scene with

```
emwave_cli --config=configs/waveguide.json --run-mode=sweep
```

It prints S21 and S11 as CSV; `configs/SCHEMA.md` lists the columns. The numbers
below are what the scenes give as shipped, and `tests/measurement/test_scenes.c`
checks them.

## Waveguide with a dielectric block (`configs/waveguide.json`)

A WR-90 waveguide (22.86 mm wide, 8.2-12.4 GHz) with a 12.573 mm long block of
relative permittivity 2.4 that fills its cross-section. The two faces of the block
reflect, and the reflections interfere, so |S11| rises and falls across the band.
This has an exact closed-form solution. The sweep agrees with it to better than
0.001 in |S11| and |S21|.

## Iris filter (`configs/iris_filter.json`)

A six-section H-plane bandpass filter: seven pairs of thin metal irises in a
waveguide 1.372 inches (34.85 mm) wide. The design is from

> M. H. Bakr, J. W. Bandler, N. Georgieva and K. Madsen, "A hybrid aggressive space
> mapping algorithm for EM optimization", report SOS-98-34-R, McMaster University,
> November 1998, Table II (last column) and Fig. 11.
> <https://www.sos.mcmaster.ca/SOS_Publications/1998/SOS-98-34-R.pdf>

It goes back to L. Young and B. M. Schiffman, "A useful high-pass filter design",
Microwave Journal, vol. 6, 1963. The irises are 0.02 inches thick. The published
dimensions, in inches, from the outside to the middle:

| Iris opening (2W) | 1.02688 | 0.94792 | 0.90200 | 0.89328 (middle iris) |
| --- | --- | --- | --- | --- |
| **Section length (L)** | 0.63695 | 0.63977 | 0.65694 | |

The scene rounds each of them to a grid of 0.01 inches along the waveguide and
1.372/138 inches across it, which gives sections of 64, 64, 66, 66, 64 and 64 cells
and openings of 104, 96, 90, 90, 90, 96 and 104 cells. Nothing was adjusted to improve
the match. The passband the filter was designed for is the specification in eq. (13)
of the report, not a measured result. The published |S11| is the response the authors
computed with HFSS:

| | Report | This scene |
| --- | --- | --- |
| Passband, \|S11\| ≤ 0.16 | 5.4-9.0 GHz (specification) | 5.39-9.00 GHz |
| Centre of the passband | 7.2 GHz (from the specification) | 7.19 GHz |
| \|S11\| at 19 frequencies from 5.4 to 9.0 GHz | read from Fig. 11 (HFSS) | differs by 0.028 (rms), 0.057 at most |

- The report does not say whether L runs between the faces or the centres of the
  irises. The scene uses the faces. With centres the passband would come out at
  5.44-9.20 GHz, which does not fit the published curve.
- On a grid twice as fine, the passband is 5.36-9.04 GHz, and |S11| from 5.6 to
  9.0 GHz is within 0.021 of the published values. At 5.4 GHz it is 0.13 lower: the
  edge is steep there, and it moves by about 0.03 GHz between the two grids.
- The run takes about 30,000 steps, because the fields ring for a long time at the
  lower edge of the passband.

## CPW filter (`configs/cpw_filter.json`)

This scene is not usable and is kept only for reference. A coplanar waveguide cannot
be represented by a 2D solver with Ez out of the plane, and the source of this scene
sits inside a metal block, so nothing radiates. A sweep of it stops with an error.

## How fine a grid

Count the cells per wavelength in the densest material at the highest frequency:
c / (f · √epsr) divided by the cell size. This is the largest error in |S11| or
|S21| between 8.2 and 12.4 GHz for an 11.43 mm dielectric block in a WR-90
waveguide, compared with the exact solution:

| Cells across the waveguide | epsr = 2.5 | epsr = 4 | epsr = 9 |
| --- | --- | --- | --- |
| 10 | 0.067 (6.7 cells per wavelength) | 0.180 (5.3) | 0.745 (3.5) |
| 20 | 0.016 (13) | 0.026 (11) | 0.208 (7.1) |
| 40 | 0.004 (27) | 0.006 (21) | 0.051 (14) |
| 80 | 0.001 (53) | 0.001 (42) | 0.013 (28) |

Use at least 20 cells per wavelength for errors of about 0.01, and more for a dense
material or a sharp resonance. Halving the cell size cuts the error to about a
quarter. Thin or narrow metal parts need cells small enough to draw them, whatever
the wavelength is.

## Making your own

Copy a scene and change the grid, material rectangles, source, ports and sweep
settings. Rectangles are painted onto every cell they touch, so for thin parts choose
coordinates in the middle of cells, as the scenes above do; a scene drawn this way has
to be redrawn if `nx` or `ny` changes. `configs/SCHEMA.md` documents every field and
what a sweep needs.
