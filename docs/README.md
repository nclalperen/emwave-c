# emwave-c

Real-time 2D finite-difference time-domain (FDTD) electromagnetic simulator written in portable C with an SDL2 UI. Builds on Windows (MSVC, MSYS2), Linux, and macOS via CMake.

## Highlights
- Three CPML boundary presets that reflect less than -60 dB in the test scenes of `tests/physics/test_boundary.c`, and a simpler Mur boundary (about -27 dB for a wave that arrives head-on).
- Built-in instrumentation: a probe with a live scope, color and scope scales that follow the field or hold, paint tools, and CSV export. The Dear ImGui front-end adds an FFT pane.
- Reproducible builds: MSVC flow uses the bundled vcpkg manifest (SDL2, SDL2_ttf); Linux/macOS use upstream packages with the same CMake configuration.

## Quick start
Run all commands from the root of the repository, cloned with `git clone --recurse-submodules` (in an existing clone: `git submodule update --init`).

### Windows (Visual Studio + vcpkg)
Install Git, a current [CMake](https://cmake.org/download/), Visual Studio with the "Desktop development with C++" workload, and [vcpkg](https://learn.microsoft.com/vcpkg/get_started/get-started) with `VCPKG_ROOT` set to its folder. `git` and `cmake` have to be on your `PATH`. Then:
```powershell
cmake -S . -B build -DCMAKE_TOOLCHAIN_FILE="$env:VCPKG_ROOT/scripts/buildsystems/vcpkg.cmake" -DVCPKG_TARGET_TRIPLET=x64-windows
cmake --build build --config Release --parallel
.\build\Release\emwave.exe
```
The first configure builds SDL2 and SDL2_ttf from `vcpkg.json`. The build puts both front-ends, `emwave.exe` and `emwave_imgui.exe`, into `build\Release` along with the required SDL DLLs and the bundled font.

Two PowerShell wrappers find Visual Studio, load its environment and run CMake for you. Both take `-Clean` and `-Config Release|Debug`, and both leave the shell in the build folder:
- `.\build-msvc.ps1` builds everything in `build`.
- `.\build-imgui.ps1` builds only `emwave_imgui`, in `build-imgui`.

### Windows (MSYS2)
Use the *MSYS2 UCRT64* shell; the MINGW64 repository no longer has SDL2_ttf.
```bash
pacman -Syu --needed base-devel mingw-w64-ucrt-x86_64-toolchain \
  mingw-w64-ucrt-x86_64-cmake mingw-w64-ucrt-x86_64-ninja \
  mingw-w64-ucrt-x86_64-sdl2-compat mingw-w64-ucrt-x86_64-sdl2-ttf
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
./build/emwave.exe
```
If pacman asks to close the terminal after updating itself, open it again and repeat the `pacman` line.

### Linux / macOS
```bash
sudo apt-get install -y build-essential cmake ninja-build libsdl2-dev libsdl2-ttf-dev   # Ubuntu example
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
./build/emwave
```
macOS users can substitute Homebrew (`brew install cmake ninja sdl2 sdl2_ttf`) with the same CMake invocation.

## Detailed build notes

### Visual Studio
OpenMP is detected automatically; if you see `OpenMP not found` ensure the Desktop C++ workload is installed.

### Linux/macOS options
- **Ninja (recommended):**
  ```bash
  cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
  cmake --build build
  ```
- **Makefiles:**
  ```bash
  cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
  cmake --build build
  ```
OpenMP is used when CMake finds it. To build without it, add `-DCMAKE_DISABLE_FIND_PACKAGE_OpenMP=ON`.

## Running tests
After configuring with CMake, run the unit test suite from the build directory:
```bash
cd build
ctest --output-on-failure            # single-config generators (Ninja/Make)
ctest -C Release --output-on-failure # multi-config (Visual Studio/MSVC)
```
The tests cover configuration loading/validation, FDTD core allocation paths, and analysis/ports instrumentation. CI runs the same `ctest` invocation plus a headless smoke run of `emwave_cli` on every push and pull request.

## Headless CLI usage
The `emwave_cli` binary runs the solver without any SDL/UI dependencies so you can script sweeps and batch runs:
```bash
./build/emwave_cli --config configs/waveguide.json --run-steps=2000
./build/emwave_cli --config configs/iris_filter.json --run-mode=sweep
```
Key flags:
- `--config=PATH` loads a JSON scene (see `configs/SCHEMA.md`).
- `--run-mode=fixed|sweep` selects a fixed-step run or an S-parameter sweep (default: fixed).
- `--run-steps=N` sets total steps when `run-mode=fixed` (default: 1000).
- `--boundary=cpml|mur` chooses the absorbing boundary model (default: CPML).
- `--profile` prints a short profiling summary (steps, wall time, steps/s).
- `--probe-log=PATH` enables probe logging to a text file; `--no-probe-log` disables it.
CLI flags always override values coming from the JSON config.

## Running the simulator
After building, launch from the project root, where the front-ends find `configs/`:
```powershell
.\build\Release\emwave.exe     # Windows
```
```bash
./build/emwave                 # Linux/macOS/MSYS2
```

### Material blocks (ImGui front-end)
- Launch `emwave_imgui`, open the **Materials / Blocks** panel, and use `+ Add Block` for a default dielectric square or `+ Add Block from Material` to start from a library preset (Copper, FR4, etc.).
- Select a block to edit its material/type and the normalized coordinates `x0/y0/x1/y1`; the panel shows the corresponding meters using the current domain size. If `x1` or `y1` ends up below `x0` or `y0`, it is set to 0.01 above it.
- Materials drop-down comes from the Phase 2 library (11 presets). Switching materials swaps in the library's `epsr` and `sigma`, or the PEC tag for a metal; loss tangents are listed but not simulated. Dielectric fields expose editable `epsr`/`sigma`, while PEC/PMC hide them.
- Filtering options: pick a material in the browser and enable **Filter by selected material**. With **Auto-filter on selection** on, picking a material in the **Material Legend** turns the filter on by itself. Paint mode works next to blocks, but any change to the blocks removes what was painted by hand.
- Example microstrip stack (normalized coordinates): Copper ground (0.00,0.00)-(0.10,0.01), FR4 substrate (0.00,0.01)-(0.10,0.03), Copper trace (0.045,0.03)-(0.055,0.031). Save with `Ctrl+S`, which writes `configs/saved_config.json`, and start with `--config configs/saved_config.json` to get the blocks back.

### Number of threads
Without a setting, the solver uses one thread per 25,000 grid cells, at most 16, and leaves a quarter of the processors free, rounded down: with one to three processors it may use them all. Set `OMP_NUM_THREADS` to choose the number yourself; on grids of 1000 x 1000 and more, the number of processors can be faster.

### Configuration-driven runs
- JSON scenes live under `configs/`. The schema is documented in `configs/SCHEMA.md`.
- Override runtime parameters from the CLI; flags always win over JSON values.
  ```bash
  ./build/emwave --config configs/waveguide.json
  ./build/emwave --config configs/waveguide.json --boundary=mur
  ```
- Output artifacts, written to the folder you start the program from:
  - `probe.txt` - probe samples for each timestep, when probe logging is on: press `G` in `emwave`, or start `emwave_cli` with `--probe-log=probe.txt`. In `emwave` that flag only sets the file name; logging still starts with `G`.
  - `scope_fft.csv` (`F3` in the SDL front-end) / `fft_export.csv` (export button in the ImGui FFT pane) - spectrum of the scope.
  - `sweep_s21.csv` - S21 and S11 from an `emwave_cli` sweep.

### Controls at a glance (SDL front-end)
- `Space` pause/resume, `R` reset, `C` clear fields.
- `Y` toggle Mur vs CPML boundaries; `7`/`8`/`9` pick a CPML preset.
- Mouse drag moves sources, a click elsewhere moves the probe; `1`-`3` switch sources on and off.
- `M` toggles paint mode, `I` cycles its material (PEC, PMC, dielectric), and `O`/`P` lower or raise the dielectric's `epsr`.
- `T` cycles source types (CW, Gaussian, Ricker). The bottom timeline tray hosts sliders for frequency and steps/frame for precise control.
- `L` toggles the on-screen legend; `H` freezes the color scale; `J` freezes the scope scale; `S` toggles S-parameter ports.
- `[` `]` shrink/grow the left toolbox column, `,` `.` resize the right-side properties column.
- `-`/`=` change the height of the bottom timeline/scope tray, and `\` toggles whether the scope docks in that tray or lives in the properties column. At the default height the tray has no room for the scope, so it disappears there until you press `=` three times.
- `B` flips between dark and light UI themes; `V` (Shift+V reverses) cycles the accent palettes, and `K` (Shift+K reverses) cycles the field colormap (classic, viridis-style, plasma-style).
- `F1` shows the in-app help overlay with a condensed keyboard cheat sheet.

## Assets and fonts
- The UI ships with DejaVu Sans (`third_party/fonts/DejaVuSans.ttf`). The build copies it to `assets/fonts/DejaVuSans.ttf` next to the programs so runtime never relies on system fonts.
- Windows builds with vcpkg drop the SDL2/SDL2_ttf DLLs next to the executable.

## Repository layout
- `src/` - simulation core (FDTD updates, CPML, material system), instrumentation, and SDL2 UI.
- `include/` - headers shared between modules.
- `configs/` - JSON scene templates plus the schema.
- `scripts/` - helper PowerShell/Bash scripts for setup and builds.
- `tests/` - regression checks for solver math and config parsing.
- `third_party/` - vendored assets such as fonts and small libraries.
- `build/` - generated binaries and intermediate files (ignored by Git).

## Additional documentation
- `QUICK_START_WINDOWS.md` and `BUILDING_WINDOWS.md` - older Windows notes. Where they differ from this page (key list, MSYS2 packages), this page is right.
- `UI_OVERHAUL_GUIDE.md` - notes on potential UI replacements and future improvements.
- `SCENES.md` - short descriptions of the bundled example configs.

emwave-c is actively developed; feel free to file issues or PRs with improvements, scenes, and instrumentation ideas.
