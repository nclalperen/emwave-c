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

The scene rounds them to a grid of 0.01 inches along the waveguide and 1.372/138
inches across it. Nothing was adjusted to improve the match. Compared with the
published response, which the authors computed with HFSS:

| | Published | This scene |
| --- | --- | --- |
| Passband, \|S11\| ≤ 0.16 | 5.4-9.0 GHz | 5.40-9.03 GHz |
| Centre of the passband | 7.2 GHz | 7.21 GHz |
| \|S11\| at 19 frequencies in the passband | read from Fig. 11 | differs by 0.026 (rms), 0.066 at most |

- The report does not say whether L runs between the faces or the centres of the
  irises. The scene uses the faces. With centres the passband would come out at
  5.44-9.22 GHz, which does not fit the published curve.
- On a grid twice as fine, the passband is 5.36-9.02 GHz, and |S11| between 5.6 and
  9.0 GHz is within 0.022 of the published values.
- The run takes about 30,000 steps, because the fields ring for a long time at the
  lower edge of the passband.

## CPW filter (`configs/cpw_filter.json`)

This scene is not usable and is kept only for reference. A coplanar waveguide cannot
be represented by a 2D solver with Ez out of the plane, and the source of this scene
sits inside a metal block, so nothing radiates. A sweep of it stops with an error.

## Making your own

Copy a scene and change the grid, material rectangles, source, ports and sweep
settings. Rectangles are painted onto every cell they touch, so for thin parts choose
coordinates in the middle of cells, as the scenes above do; a scene drawn this way has
to be redrawn if `nx` or `ny` changes. `configs/SCHEMA.md` documents every field and
what a sweep needs.
