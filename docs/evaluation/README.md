# Project evaluation (December 2026)

Evaluated at commit `30174fb`. Everything here was measured by building and
running the project, unless it says "by reading". The solver numbers can be
reproduced with [`physics_probe.c`](physics_probe.c), which runs in about two
seconds.

## Summary

The core is accurate and the code is memory-safe, but two headline features do
not work: the default absorbing boundary (CPML) reflects like a metal wall, and
the S-parameter sweep returns meaningless numbers. The tests pass anyway because
none of them checks a field value.

## What is solid

| Area | Evidence |
| --- | --- |
| Interior field update | Metal-cavity resonance within 0.002% of the exact frequency, in vacuum and in εr = 4 |
| Memory safety | All 7 CTest entries pass under address and undefined-behaviour sanitizers; about 9,800 mutated config files caused no crash; cppcheck reports nothing |
| Core/UI separation | `emwave_core` has no SDL dependency, and the CLI, both GUIs and the tests link it |
| Linux build | CLI, `emwave` and `emwave_imgui` all build and run on Ubuntu 24.04 |

## Gaps

### 1. The results are wrong

**1.1 CPML does not absorb.** Same pulse, same grid, error against a domain too
large for its walls to matter:

| Boundary | Reflection |
| --- | --- |
| Bare metal wall | +4.1 dB |
| CPML Default, as shipped | **+1.5 dB** |
| Mur, as shipped | −26.7 dB |
| CPML with correct coefficients | **−89.2 dB** |

About 65% of a pulse's energy is still in the box after 1,000 steps. The README
and the SDL status box both claim "< −60 dB"; the status box text is hardcoded
(`src/ui/ui_render.c:250`).

Cause, in `cpml_build_coeffs()` (`src/core/boundary.c`): the exponent
`exp(-(σ/κ + α)·dt)` is missing a division by ε₀, so every `b` is 1 and every `c`
is 0. Adding only the ε₀ and a suitable σ reaches just −25 dB. E and H also need
separate coefficients at their own half-cell positions, and σ_max has to follow
the cell size.

**1.2 Every bundled S-parameter sweep prints zero.**

| Scene | S21 as shipped | Why |
| --- | --- | --- |
| `cpw_filter.json` | exactly 0 | The source sits inside a metal block |
| `waveguide.json` | about 1e-157 | 400 steps is too short for the wave to reach port 2 |
| Built-in default | about 1e-119 | Same, with 200 steps |

Given 1,500 steps, the waveguide reports S21 = 1.54. A passive structure cannot
exceed 1.

**1.3 The sweep method is unsound** (`run_sweep_mode()` in `src/app/cli_runner.c`):

- It resizes the grid for each frequency, so the structure shrinks as frequency
  rises. The 0.600 m CPW domain is simulated as 1.666 m at 3 GHz and 0.833 m at
  6 GHz. It always spans the same number of wavelengths.
- It never retunes the source, which stays at 4.5 GHz.
- S21 is a plain ratio of the two port voltages. Incident and reflected waves are
  not separated, and the recorded port current is never used.

**1.4 The S11, VSWR and Smith chart displays are not measurements.** By reading
`load_sparameter_csv()` in `main_imgui.cpp`: S11 is computed as √(1 − S21²) and
plotted with zero phase, so every Smith chart point falls on the real axis.

**1.5 Smaller physics issues**

- Sources are distorted: `val / (1 + 0.1·|val|)` halves an amplitude-10 source and
  adds a third harmonic at −19.5 dBc.
- Loss tangent and μr are shown in the material library but never reach the solver,
  so FR4 is simulated as lossless.
- A 2D TMz solver (Ez out of plane) cannot represent a coplanar waveguide. It does
  model H-plane rectangular waveguides, such as iris filters and bends, whose
  published S-parameters would make good test cases.

### 2. Nothing would catch these errors

- No unit test calls `fdtd_step()`.
- The sweep test only checks that the CSV header was printed, so it passes with
  S21 = 0.
- CI builds on Ubuntu only. The README also claims Windows and macOS.

### 3. The interface

- On first launch at the default window size, the ImGui side panels are collapsed
  to slivers and the ruler labels overlap.
- `src/app/main_imgui.cpp` is 10,244 lines. Its `main()` alone is about 4,500.
- Two GUIs, `emwave` and `emwave_imgui`, are maintained in parallel.
- Hand-painted materials are not saved: scene files store only rectangles, at most
  16 (by reading).
- The README says `M` toggles the boundary. The key is actually `Y`.

### 4. Speed

The shipped loop runs at about 80 million cells/s on one core and 320 million on
four. A stripped-down kernel (flat arrays, precomputed coefficients, no absorber or
sources, AVX2) reached 280–450 million in double precision and 840–1,100 million in
single precision on one core. Treat those as an upper bound; 3–5× looks realistic.

`--profile` uses `clock()`, which adds up time across threads. It reported 4 threads
as slower than 1 when they were actually 3.5× faster.

### 5. The repository

- 9,907 of 10,062 tracked files (109 MB) are FFmpeg source code that nothing builds.
  The app only looks for an installed `ffmpeg` program.
- `main` has no license. A GPL-3.0 commit (`7d7dafe`) sits unmerged on
  `claude/readme-overhaul-linkedin-cv1d5c`.
- 22,471 lines of old versions are in `src/legacy/`. Leftovers in the root include
  `my_changes.patch`, `tmp_snip.txt`, `orig_main_imgui.cpp` and `_nul`.
- Sweep CSV on stdout is mixed with progress lines (600 of 611 lines in one run).
- There are no releases and no way to try the app without compiling it.

## Design chats

Each chat should read this file first and own the files listed, so that branches do
not collide.

| Chat | Owns | Can start |
| --- | --- | --- |
| A. Solver correctness | `src/core/{boundary,fdtd_core,sources}.c`, new `tests/physics/` | Now |
| B. Cleanup and release | root files, `ffmpeg/`, `src/legacy/`, CI, `README.md` | Now |
| C. Product direction | no code; writes a decision record in `docs/` | Now |
| D. S-parameters and scenes | `src/core/{ports,analysis}.c`, `src/app/cli_runner.c`, `configs/` | Design now, build after A |
| E. Interface | `src/app/main_imgui.cpp`, `src/ui/` | Design now, build after C |
| F. Speed | `src/core/fdtd_core.c`, `include/types.h` | After A, same files |

### A. Solver correctness

Fix the CPML and the source distortion, and add physics tests that run in CI. Done
when the tests check: CPML reflection below −60 dB, cavity resonance within 0.1%,
reflection from a dielectric slab against the Fresnel formula, and output that scales
linearly with source amplitude. Replace the hardcoded "−60 dB" text with a true
statement.

### B. Cleanup and release

Remove FFmpeg and the leftovers, settle the license, add Windows to CI, and publish
downloadable builds. Correct the README where it disagrees with the program. Done when
the checked-out files (not counting git history) are under 20 MB and a tagged release
has a Windows build attached.

### C. Product direction

Decide who this is for: a visual teaching and portfolio piece, or a tool engineers
trust for numbers. Also decide which GUI survives, and whether to offer a browser
version (the C core and SDL/ImGui can both target WebAssembly). Done when a one-page
decision record settles these three questions.

### D. S-parameters and scenes

Redesign the sweep around one broadband pulse per run on a fixed grid. Separate
incident from reflected waves, and report complex S11 and S21. Replace the CPW scene
with an H-plane waveguide filter. Done when a published filter response is reproduced
and |S11|² + |S21|² is within 2% of 1 for lossless scenes.

### E. Interface

Split `main_imgui.cpp` into panels with clear state ownership, fix the first-launch
layout, and save painted materials. Done when `main()` is under 300 lines and
screenshots at 1280×800 and 1920×1080 show every panel usable.

### F. Speed

Move to flat arrays with precomputed coefficients, and decide between single and double
precision. Done when throughput is at least 3× today's and all of A's tests still pass.
