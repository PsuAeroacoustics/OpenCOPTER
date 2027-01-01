# OpenCOPTER
OpenCOPTER (COupled Potential Theory Extensions for Rotors) is a library for fast and efficient simulation of multirotor aerodynamics. Documentation for OpenCOPTER can be found [here](https://psuaeroacoustics.github.io/)

# Table of Contents
1. [Dependencies](#dependencies)
	1. [Recommended setup and build (Linux)](#recommended-setup-and-build-linux)
	2. [Required Dependencies](#required-dependencies-if-building-without-anaconda)
	3. [Optional Dependencies](#optional-dependencies)
	4. [Example/Validation Project Dependencies](#examplevalidation-project-dependencies)
2. [Building](#building)
	1. [Build Types (`-b`)](#build-types--b)
	2. [Configurations (`-c`)](#configurations--c)
3. [Running the Examples](#running-the-examples)
4. [Airfoil Models](#airfoil-models)
	1. [libNeuralFoil](#libneuralfoil)
	2. [Compressibility Corrections](#compressibility-corrections)
	3. [Yawed Flow](#yawed-flow)
	4. [Root End Drag](#root-end-drag)
5. [Bound Circulation and Near Wake](#bound-circulation-and-near-wake)
	1. [Roll-Up of the Outboard Sheet](#roll-up-of-the-outboard-sheet)
	2. [Vortices Close to a Blade](#vortices-close-to-a-blade)
6. [OC Fly](#oc-fly)
	1. [Dependencies](#oc-fly-dependencies)
	2. [Command Line](#command-line)
	3. [Geometry File](#geometry-file)
	4. [Parameters File](#parameters-file)
	5. [Inflow Order](#inflow-order), [In-Plane Inflow](#in-plane-inflow), [Field Strength](#field-strength) and [Streamtube Map](#streamtube-map)
	6. [Fuselage](#fuselage)
7. Validation cases
	1. [HART-II Airloads and Noise](#hart-ii-airloads-and-noise)
	2. [Caradonna&ndash;Tung Rotor in Hover](#caradonnatung-rotor-in-hover)
	3. [H-34 at High Advance Ratio](#h-34-at-high-advance-ratio)
	4. [AH-1/OLS Blade-Vortex Interaction Noise](#ah-1ols-blade-vortex-interaction-noise)
	5. [Harrington Rotor 1 in Hover](#harrington-rotor-1-in-hover)
	6. [ROBIN Fuselage Pressures](#robin-fuselage-pressures)
8. [References](#references)

## Dependencies


OpenCOPTER has a number of dependencies that need to be setup and installed first. Some of these are provided as git submodules and are largely transparent to the user. If you are cloning a fresh repository run:
```
	git clone --recurse-submodules https://github.com/PsuAeroacoustics/OpenCOPTER
```

If the repository is already cloned, but submodules were not cloned, run the following command to acquire the submodules:

```
	git submodule update --init --recursive
```

Setting up the remaining dependencies is described below.

### Recommended setup and build (Linux)

The recommended way to setup and build OpenCOPTER is by using the included anaconda environment. This process is already automated and OpenCOPTER can be setup and built by calling the build_linux.sh script. This script automates the process of creating the anaconda environment, activating it, and building OpenCOPTER and its dependencies.

General usage of the script is simple:
```
$ ./build_linux.sh --help
Usage: ./build_linux.sh [cpu_target] [build_mode]

CPU Target (default: native):
  native            - Build for native CPU
  generic           - Build for generic CPU (AVX)
  generic-avx       - Build for generic CPU with AVX
  generic-avx2      - Build for generic CPU with AVX2
  generic-avx512f   - Build for generic CPU with AVX512F

Build Mode (default: release):
  debug             - Debug build (native CPU only)
  release           - Release build
```

### Required Dependencies if building without Anaconda

- The LLVM D Compiler (ldc) (https://github.com/ldc-developers/ldc)
- cmake 3.24 or greater and a C++23 compiler, for the C++ bindings and libNeuralFoil. Every dub build uses them
- SLEEF (https://sleef.org/), except on Apple silicon
- On Linux, OpenBLAS (https://www.openblas.net/), Lapack and Lapacke. macOS has them in its Accelerate framework

**Linux (Ubuntu)**

Most of these dependencies can be obtained through the apt package manager on Ubuntu. Make sure the development version of the packages are installed:

```
	sudo apt install ldc
	sudo apt install libopenblas-dev
	sudo apt install liblapack-dev
	sudo apt install liblapacke-dev
```

> **Warning:** Ubuntu 22.04's OpenBLAS (0.3.20) returns wrong matrix inverses on some CPUs with AVX-512, where it uses its Cooperlake kernels. OpenCOPTER then stops with `LAPACK returned a wrong ... inverse`. Older versions of OpenCOPTER did not check for this and could give wrong results. To see which kernels it uses, run `OPENBLAS_VERBOSE=2 python3 -c "import ctypes; ctypes.CDLL('libopenblas.so.0')"`. If it prints `Core: Cooperlake`, run `export OPENBLAS_CORETYPE=SkylakeX` before using OpenCOPTER, or use the conda environment instead.

The exception to this is SLEEF. As OpenCOPTER statically links SLEEF, when configuring it with cmake, make sure that the `-DBUILD_SHARED_LIBS=OFF` flag is passed to cmake. OpenCOPTER expects that SLEEF is installed in `/usr/local/lib` which is the default prefix on linux and macOS

**macOS**

Homebrew can be used to install most of these dependencies. The exception is SLEEF, which while there is a brew formula, it doesn't build the static library. This can be built the same way as the linux version. It is expected to be installed in `/usr/local/lib` on macOS as well.

Using Homebrew:
```
	brew install dub
	brew install ldc
	brew install cmake
```

**Windows**

Unfortunately OpenCOPTER does not support Windows natively at this time. Work is being done to get support going but for the time being, WSL and WSL2 can be used to run this code using the linux directions above.

### Optional Dependencies

- libvtk

Building the library with vtk support links libvtk through the `dependencies/vtkd` submodule. The anaconda environment provides VTK 9.2.6. Configurations with the `-novtk` suffix do not need it.

### Example/Validation Project Dependencies

The examples and validation cases run through [OC Fly](#oc-fly) and need its dependencies. Their comparison scripts also use matplotlib, and the noise cases PSU-WOPWOP [[1](#ref-1)], with our coupling library wopwopd (https://github.com/PsuAeroacoustics/wopwopd.git, the submodule `oc_fly/dependencies/wopwopd`).

## Building

Once all the dependencies have been installed, run the following command to build the library:

```
	dub build -c library-novtk -b release --compiler=ldc2
```

This command builds the library without vtk support as a portable release build using the ldc compiler. There are a number of different configurations and build types that can be used.

### Build Types (`-b`)


| Build Type                         | Description                                    |
|------------------------------------|------------------------------------------------|
| debug                              | Basic debug mode, no optimizations.            |
| release                            | Portable release build. Non-CPU specific optimizations enabled |
| release-native                     | Native release build. Optimizes for host CPU   |
| release-native-512                 | Native release build. Optimizes for host CPU, Encourages use of AVX512 instructions, suppressing compiler instruction heuristics |
| release-generic-avx                | Portable release mode with AVX enabled         |
| release-generic-avx2               | Portable release mode with AVX2 enabled        |
| release-generic-avx512f            | Portable release mode with AVX512F enabled     |

OpenCOPTER has been designed so that the compilers auto-vectorizer can be judiciously employed. This means that there may be large performance gains by using the `-native` build types. However it is important to note that these builds will *not* be portable.

### Configurations (`-c`)

| Configuration                 | Description                                                                 |
|-------------------------------|-----------------------------------------------------------------------------|
| library                       | Builds the dynamic library for use with other D code. No python wrappers included |
| library-novtk                 | Builds the dynamic library for use with other D code. Python wrappers and VTK support excluded |
| `library-python<version>`     | Builds the dynamic library for use with other D code. Python wrappers are built for the specific version of python. `<version>` is 33 to 39 or 310 to 314, for Python 3.3 to 3.14 |
| `library-python<version>-novtk` | Builds the dynamic library for use with other D code. VTK support excluded. Python wrappers are built for the specific version of python. `<version>` is 33 to 39 or 310 to 314, for Python 3.3 to 3.14 |

**-novtk**

The configurations that have a `-novtk` suffix disable linking to the libvtk libraries and turns OpenCOPTER vtu* functions into no-ops. This ensures that no source code changes are required when building without libvtk support.
## Running the Examples

The library comes with three small API examples, each of which builds a rotor and runs it for a few revolutions: `examples/python/example.py` (Python, after a `library-python<version>` build), `examples/c` and `examples/cpp` (`make` in their folders; the C++ one is built as C++23).

The examples of complete aircraft and the validation cases are inputs to [OC Fly](#oc-fly), in `oc_fly/example`. An aircraft whose geometry file names its `parameter_file` runs with

```
	python3 oc_fly/oc_fly --aero -input_geom oc_fly/example/helinovi.json5
```

and `-input_param FILE` gives the parameters for one that does not, or replaces them. Add `--acoustics` to run PSU-WOPWOP (`wopwop3` on the PATH) on the deck each run writes, or run `wopwop3` in the run directory yourself.

**Aircraft examples.** These show the inputs and have no data to compare with.

| Geometry | What it shows |
|---|---|
| `helinovi.json5` | HELINOVI main and tail rotor, wind-tunnel model, with noise |
| `helinovi_hybrid/helinovi.json5` | the same, with the main rotor's vortices moving the tail rotor's wake (`hybrid`, see [Parameters File](#parameters-file)) |
| `tilter_lifter/tilter_lifter.json5` | tilting propeller and lift rotor; see its `README.md` |
| `notional_evtol.json5` | notional lift-plus-cruise eVTOL, three flight conditions |
| `test_evtol.json5` | eVTOL read from an OpenVSP model (`test_evtol.vsp3`) |
| `Tandem_system.json5`, `Tandem_system_rotors_only.json5` | tandem wings with lift rotors and cruise propellers, from OpenVSP, with and without the wings |
| `prop_wing.json5` | propeller in front of a wing, from OpenVSP |
| `single_prop.json5` | one propeller, from OpenVSP |
| `single_rotor.json5` | one rotor, written by hand |

**Validation cases.** Each has a script that runs oc_fly and compares with the measurements; the sections below give the current results.

| Case | Folder | Measured | Script |
|---|---|---|---|
| [HART-II](#hart-ii-airloads-and-noise) (BL, MN, MV descent) | `hart_ii.json5`, `hart_ii/` | airloads, BVI noise, wake, trim (DLR's data, not in the repository) | `compare_airloads.py`, `compare_acoustics.py` |
| [Caradonna&ndash;Tung](#caradonnatung-rotor-in-hover) (hover) | `caradonna_tung/` | section lift, thrust, tip-vortex path | `caradonna_tung.py` |
| [Harrington rotor 1](#harrington-rotor-1-in-hover) (hover, single and coaxial) | `harrington/` | thrust and torque | `harrington.py` |
| [H-34](#h-34-at-high-advance-ratio) (&mu; 0.46&ndash;1.05) | `h34/` | thrust, torque, H-force, cyclic | `h34_trim.py` |
| [AH-1/OLS](#ah-1ols-blade-vortex-interaction-noise) (BVI descent) | `ols/` | microphones, blade pressures | `ols_trim.py` |
| [ROBIN](#robin-fuselage-pressures) (&mu; 0.15, 0.23) | `robin/` | fuselage pressures | `robin_compare.py` |

## Airfoil Models

Each blade gets a `BladeAirfoil`, which assigns airfoil models to spanwise extents. The models are:

| Model                 | Data                                                                   |
|-----------------------|------------------------------------------------------------------------|
| `ThinAirfoil`         | 2&pi; lift slope, no drag                                              |
| `AeroDAS`             | A single polar (e.g. from XFOIL), extended post stall by the AERODAS model [[2](#ref-2)] |
| `C81`                 | A C81 deck tabulated against angle of attack and Mach number           |
| `NeuralFoil`          | libNeuralFoil, from the airfoil's coordinates, against angle of attack and Reynolds number |
| `CompressibleAirfoil` | Wraps any of the above with compressibility corrections                |

The section Reynolds number passed to the models is computed from the chord and the velocity across the quarter-chord line (c cos&Lambda; and U<sub>n</sub> at a sweep &Lambda;) and the atmosphere's viscosity, `dynamic_viscosity/density`. The `kinematic_viscosity` of an `OC_Atmosphere` is not read.

### libNeuralFoil

[libNeuralFoil](https://github.com/ramcdona/libNeuralFoil) is a C++ implementation of Peter Sharpe's [NeuralFoil](https://github.com/peterdsharpe/NeuralFoil) [[3](#ref-3)], a neural network trained on XFOIL results [[4](#ref-4)]. It is the `dependencies/libNeuralFoil` submodule and is built automatically when the submodule is checked out. To leave it out, configure with `cmake -B build -DOPENCOPTER_ENABLE_LIBNEURALFOIL=OFF` before the first `dub build`, in which case creating a NeuralFoil model fails with an explanatory error.

The model works as follows:

- The coordinates (Selig order: trailing edge, upper surface, leading edge, lower surface, trailing edge) are normalized and fitted with Kulfan CST parameters [[5](#ref-5)] by libNeuralFoil.
- The network is precomputed once per airfoil onto an (&alpha;, log Re) table and sampled bilinearly. A direct inference costs about 0.2 ms, which is far too slow to call per element per time step. The table takes under a second to build and is shared by every model of the same airfoil.
- Past each Reynolds number's stall points the network is extrapolating, so the table replaces it there with a Viterna-Corrigan extension [[6](#ref-6)] to &plusmn;180&deg;, giving reverse-flow sections a physical polar. The pitching moment is zero there.
- The zero-lift angle used by the circulation solution is evaluated at `reference_reynolds` (default 10<sup>6</sup>).

The weights are read from the submodule (`external/NeuralFoil/neuralfoil/nn_weights_and_biases`) by default; set `OPENCOPTER_NEURALFOIL_DIR`, or in C and C++ the `data_file` and `scale_file` options, to point elsewhere.

NeuralFoil is incompressible. For rotors, wrap it in a `CompressibleAirfoil` as shown below.

Transition matters more than compressibility for rotor power. With the default free transition (`xtr_upper = xtr_lower = 1`, `n_crit = 9`), the NeuralFoil drag of the HART-II section near zero lift is about 0.006, against 0.0104 in the C81 deck; tripping both surfaces at 5% chord brings it to 0.0106. On the HART-II baseline (BL) case, the free-transition profile power is more than a third below that of the C81 deck, and the tripped section's is within 2% of it. Choose `xtr` and `n_crit` to match the transition the blades actually see. XFOIL's default `n_crit` of 9 represents a quiet wind tunnel. A rotor blade flies through its own and the other blades' wakes; `n_crit = 4` corresponds to about 0.55% turbulence (n<sub>crit</sub> = &minus;8.43 &minus; 2.4 ln Tu [[7](#ref-7)]) but its drag on the HART-II blades is still about 25% below that of the table DLR supplied, so the HART-II example trips both surfaces at 5% chord (see [HART-II Airloads and Noise](#hart-ii-airloads-and-noise)).

### Compressibility Corrections

`CompressibleAirfoil` applies two compressibility corrections, plus tip relief for the second:

- **Prandtl-Glauert** scaling of lift [[8](#ref-8)] by &beta;<sub>ref</sub>/&beta;, from the Mach number the data was produced at (`reference_mach`, 0 for XFOIL or NeuralFoil data) to the section Mach number, or to the drag-divergence Mach number M<sub>dd</sub> at the section's angle where that is lower, so the factor stays finite through M = 1. It is tapered out over 5&deg; past stall so that separated lift is not inflated, and reversed sections have none. It is refused for a C81 deck, which already contains its Mach dependence.
- **Drag divergence**: &Delta;c<sub>d</sub> = k<sub>dd</sub>(M &minus; &Delta;M<sub>tip</sub> &minus; M<sub>dd</sub>)<sup>3</sup> above M<sub>dd</sub> = m<sub>dd0</sub> &minus; k<sub>&alpha;</sub>|&alpha; &minus; &alpha;<sub>0</sub>|. The standard constants, m<sub>dd0</sub> = 0.76, k<sub>&alpha;</sub> = 1.35 and k<sub>dd</sub> = 30, are fitted to rotor profile-power data: the zero-lift profile-power rise OVERFLOW-2 computed for the H-34 rotor [[9](#ref-9)] (Appendix 11.13), and Carpenter's hover at M<sub>tip</sub> = 0.70 [[10](#ref-10)]. The `prandtl_glauert_drag_divergence` preset uses them. M<sub>dd</sub> is not taken below 0.3. Drag divergence is off by default.
- **Tip relief**: &Delta;M<sub>tip</sub> ramps from zero, one chord inboard of the tip, to 0.08 at the tip in the standard relief. It is set per blade with `set_tip_relief` and acts on drag only. It delays the drag-divergence correction, and a C81 deck, whose drag rise is in its tables, looks its drag up at the relieved Mach M &minus; &Delta;M<sub>tip</sub>, though not below the first Mach number of its drag table. Lift is looked up at the true Mach.

Compressibility enters through the sectional c<sub>l</sub> and c<sub>d</sub>. The table, corrections included, is inside the circulation solve (see [Bound Circulation and Near Wake](#bound-circulation-and-near-wake)), so the bound circulation and the wake see it too.

Python:
```python
nf = create_neuralfoil_naca4("0012")                  # or create_neuralfoil(x, y), create_neuralfoil_from_selig_file(path)
airfoil = create_compressible_airfoil_prandtl_glauert_drag_divergence(nf)    # standard drag-divergence constants
blade_airfoil = BladeAirfoil([airfoil], [[0, 47]])
set_tip_relief(blade_airfoil, 0.08, 1.0)
```

C++:
```cpp
auto nf = opencopter::AirfoilModel::neuralfoil_naca4("0012");
auto airfoil = opencopter::AirfoilModel::compressible(nf, opencopter::CompressibilityOptions::prandtl_glauert_drag_divergence());
```

C:
```c
OC_AirfoilModel* nf = oc_neuralfoil_create_naca4("0012", NULL);   /* NULL: default options */
if (!nf) fprintf(stderr, "%s\n", oc_airfoil_last_error());
OC_CompressibilityOptions copt;
oc_compressibility_options_prandtl_glauert_drag_divergence(&copt);
OC_AirfoilModel* airfoil = oc_compressible_airfoil_create(nf, &copt);
/* ... oc_blade_airfoil_create(...); oc_blade_airfoil_set_tip_relief(blade_af, 0.08, 1.0); */
```

### Yawed Flow

Section lift and the table drag come from the flow across the quarter-chord line, u<sub>t</sub> and u<sub>p</sub>, by the independence principle [[11](#ref-11)]. The flow along that line, u<sub>r</sub>, positive outward, is about &mu; cos &psi; in edgewise flight. The tables were measured with no spanwise flow, so they leave out any force it causes. Writing U<sub>n</sub> = (u<sub>t</sub><sup>2</sup> + u<sub>p</sub><sup>2</sup>)<sup>1/2</sup> and U = (U<sub>n</sub><sup>2</sup> + u<sub>r</sub><sup>2</sup>)<sup>1/2</sup>, the yawed-flow setting chooses how that force is modelled:

- `off` (the default): no spanwise force.
- `friction`: skin friction, with the section's zero-lift drag coefficient c<sub>d0</sub> as its coefficient, acts along the whole in-plane velocity. This adds a spanwise force dC<sub>R</sub> = &frac12;(c/&pi;) c<sub>d0</sub> U u<sub>r</sub>, and raises the drag by &frac12;(c/&pi;) c<sub>d0</sub> (U &minus; U<sub>n</sub>) U<sub>n</sub>, because the table's friction is at U<sub>n</sub>. Pressure drag stays with the flow across the line.

dC<sub>R</sub> points outward along the span and is normalised as dC<sub>T</sub>. On an unswept blade it acts on the hub as an in-plane force with no torque. On a swept blade this force acts along the quarter-chord line, and the output dC<sub>R</sub> is the whole spanwise force, with the part of the section's lift and drag that sweep turns along the span, whatever the setting. At high advance ratio it is a large part of the rotor's H-force, which is aft at &psi; = 0 and 180&deg;, where the blade lies along the freestream. The setting is per blade:

- Python: `set_yawed_flow(blade_airfoil, "friction")`
- C: `oc_blade_airfoil_set_yawed_flow` with `OC_YAWED_FLOW_FRICTION`
- C++: `BladeAirfoil::set_yawed_flow`
- oc_fly: `"yawed_flow"` on a blade

The section's u<sub>r</sub> and dC<sub>R</sub> are read with `fill_u_rd` and `fill_dC_R`, and the blade's total spanwise force is the blade state's `C_R`.

### Root End Drag

A blade is usually joined to the hub by a root end, such as a spar, cuff or shank, that is not an airfoil, and at high advance ratio its drag matters. The root-drag setting models it from `r_start` out to the first section as a non-lifting bluff body with no circulation and no wake. Its drag uses coefficient c<sub>d</sub> on a reference chord (the first section's by default), on the velocity normal to the span (the cross-flow principle): dD = &frac12;(c/&pi;) c<sub>d</sub> U<sub>n</sub> (u<sub>t</sub>, u<sub>p</sub>). Along the root end, u<sub>t</sub> changes with radius as the rotation does, and u<sub>p</sub> is the first section's. Its loads are included in the blade state's totals: thrust `C_T`, in-plane force against the rotation `C_Db`, and the moments `C_My` and `C_Mz` about the hub. Through these they reach the rotor's thrust and torque. The setting is part of the blade geometry:

- Python: `blade.set_root_drag(r_start, c_d, chord)` on a `BladeGeometry`
- C: `oc_blade_geometry_set_root_drag`
- C++: `BladeGeometry::set_root_drag`
- oc_fly: `"root_drag"` on a blade

A zero c<sub>d</sub>, the default, disables it.

## Bound Circulation and Near Wake

Each blade's bound circulation comes from a Weissinger-L lifting-line solution [[12](#ref-12), [13](#ref-13)]. The `near_wake` model couples it to the airfoil table and to the vortex wake. That wake's filaments are convected by the freestream and the velocity of every rotor's dynamic inflow, the wings and the fuselage, and they act on the blades through Biot-Savart. The earlier `legacy` model was removed; the git tag `last-legacy-circulation` is the last version with it.

- **Near wake.** The Weissinger-L trailers are cut off after the blade has turned through the near-wake angle (40&deg; by default, rounded to whole chunks of time steps). Beyond that, the blade's own vortex-wake trailers take over. Each part of the trailed wake therefore acts on the blade once, whatever the angle.
  The trailers are integrated by the midpoint rule in the spanwise angle, with every section halfway between two points. A near wake shorter than a chord is taken as one chord long, since the equations are close to singular for shorter ones; at the default angle that never applies.
- **Table coupling.** The circulation is solved with the airfoil table inside the iteration. The section lift is then the Kutta-Joukowski lift of the circulation, and the table's zero-lift angle, lift-curve slope, Mach and Reynolds dependence, stall and compressibility corrections all reach the circulation and the wake. The unknowns are the sections' departures from the linear lift, solved by Newton's method on the coupled system with a line search; it converges to the tolerance (10<sup>&minus;8</sup> in c<sub>l</sub> by default) in 3&ndash;4 iterations in attached flow and in under 25 in deep stall, where the table slope is negative and a section-by-section update does not converge.
- **Force direction.** The lift is normal to the wind at the bound vortex, which the near wake turns by its downwash at the quarter chord. The effective angle of attack, which sets the lift's size, has the downwash at the three-quarter chord instead, where the trailers act more strongly; tilting the lift by it would overstate the induced drag. The velocity of the rest of the trailed wake is taken in the same way: the lift follows its mean over the section's bound vorticity, which for a gust that varies linearly along the chord is its value at the quarter chord. On a swept blade two parts of the near wake's velocity at the quarter chord are left out: the bound vortex's own, and the change from its trailers starting ahead of or behind the station.
- **False solutions.** The coupled equations can also converge to a solution where the near wake turns a section that meets the air at a few degrees by tens of degrees, past stall, and the next step then starts from it. When a section that meets the air at less than 15&deg; is turned by more than 20&deg;, the solve is repeated from the sections' own polar offsets and from none, and a solution that turns the sections at most half as much replaces it. This is checked when the solve converged from the previous step's offsets, and leaves out sections slower than a tenth of the fastest.
- **Failed solves.** A solve that reaches `max_iterations` from the previous step's offsets is restarted from the sections' own polars: each section's offset as if it saw no induced flow, which puts every section on the branch of the polar its kinematic angle is on. If that also reaches `max_iterations`, separated sections are decoupled, in up to eight rounds. A section is separated where the table slope is not positive, or where its lift is far from linear (an offset from the linear lift of more than half the larger of the two), at its kinematic angle or where the last stage stopped. Each round takes the separated sections whose residual still fails, the worst first (within a factor of four of the largest; the last round takes every separated section, failing or not, since decoupling some can leave a neighbour with no solution where the table's slope changes abruptly), and holds each at its polar offset. When no separated section is left failing, a round takes the worst failing sections moving slower than a tenth of the blade's fastest section, next to the reverse-flow boundary. When only attached sections still fail, typically stuck on a breakpoint of a tabulated polar, a round restarts them once from their polar offsets, if any section is decoupled, keeping the decoupled ones; the remaining rounds go on from the last offsets. A section can separate during the last round itself, so further rounds like the last go on while they find a section to decouple. A decoupled section drops out of the unknowns, but it still sheds its circulation into the trailers and is still induced on by the rest of the blade. Only its own equation, which past stall is what admits several solutions, is no longer solved. Its load is its polar's, at the angle the rest of the blade gives it. Which sections the last solve decoupled is in the circulation model's `decoupled`. A solve that still fails after the last round, or that meets a non-finite value in its inputs, circulation or table lift stops the step with an error. The error names the rotor, blade, step, worst station, residual and iteration count: an exception in D and Python, a return value of 1 and `oc_simulation_last_error()` in C, and `std::runtime_error` in C++. The wake and inflow are not updated, and the blade's solver seed keeps its value from before the step, but the step's blade and rotor loads are incomplete and must not be used.
- **Sections without onset flow.** A section whose relative speed is below 10<sup>&minus;3</sup> of the tip speed, at the reverse-flow boundary, carries no circulation: it is removed from the coupled system, so the other sections' equations hold with its circulation zero, and it keeps its kinematic angle. When a section switches off, the notch this cuts in the circulation changes the neighbours' loads; with the boundary at mid-span of a 48-element blade the blade lift changes by about 0.3%.
- **Reverse flow.** A section whose angle of attack is past &plusmn;90&deg; meets the air trailing edge first. Its circulation equation is linearized about the reversed flow: the angle is measured from the reversed chord (the angle of attack less 180&deg;) and from the reversed section's zero-lift angle, &minus;&alpha;<sub>0</sub>. Mirroring the blade chordwise maps that problem onto the forward one with the circulation unchanged, so the same influence matrix and Kutta-Joukowski relation hold; the coupling between forward and reversed sections through the trailers is the forward geometry's. Across the reverse-flow boundary the circulation then keeps its sign and falls to zero with the speed, as the force on a section pitched nose-up turns down when the flow reverses. (Linearized about the forward chord instead, a reversed section's right-hand side is that of a section at nearly &plusmn;180&deg;, and the solve did not converge on a high-advance-ratio rotor.) The bound on each section's lift offset is on the normal velocity it adds, so it grows as the section's speed falls.
- **Section kinematics.** The blade's flapping velocity (r &minus; e)&beta;&#775;, about a flap hinge at e from the shaft (oc_fly takes e from the frame the flapping motion drives; `flap_hinge_offset` on the rotor input otherwise), is part of the relative velocity, and the inflow angle is atan2(u<sub>P</sub>, u<sub>T</sub>), so the angle of attack (wrapped to &plusmn;180&deg;), section speed, Mach and Reynolds numbers, dynamic pressure and force direction are consistent and finite in every quadrant, including u<sub>T</sub> = 0 in reverse flow. At zero relative speed the inflow angle is zero and the section carries no load.
- **Sweep.** The influence matrix follows the swept quarter-chord line. A swept section meets the wind across that line, U cos&Lambda;, at about the pitch and twist over cos&Lambda;, and its chord is c cos&Lambda;, so its lift per unit radius is &rho;U&Gamma;. The airfoil table is taken as that of the section across the line, at that angle and Mach number. The blade's pitch turns the swept part of the quarter-chord line about the span axis, out of the hub plane, and the stations, the wake they release, the sections' axes and the pitch rate's velocity follow it; twist, built in or elastic, is given as that of the section along the wind. It turns the sections about the line and does not move it. The influence matrix keeps the line of the unpitched blade. The sections' forces are turned from the swept axes to thrust, in-plane and spanwise force, so a swept section's lift and drag have a spanwise part.
- **Pitch rate.** The flow-tangency condition is met at the three-quarter chord, so a section pitching at &theta;&#775; about its quarter chord gains &theta;&#775;c/(2U) in the angle that sets its circulation. The rate is the blade's own pitch rate (`set_blade_pitch_rate`) plus the elastic twist rate at each station (`set_blade_twist_rate`), both in rad/s; oc_fly sets them from the cyclic, the higher-harmonic control, the prescribed elastic twist and the pitch-flap coupling. It does not turn the force, and it is left out in reverse flow. The apparent-mass lift is not included. On HART-II it is estimated to peak at about 0.06&deg; in BL and 0.3&deg; in MN and MV.
- **Shed wake.** The unsteady lift lag comes from the shed wake, so there is no indicial function. Its core, `shed_core_radius` in average chords, is 0.25 by default. In a two-dimensional check at 0.87 R against Theodorsen's |C(k)| [[14](#ref-14)], the lift ratio at 10, 20 and 30/rev is 0.65, 0.54 and 0.51 with 0.25 chord (exact: 0.67, 0.58, 0.55), but 0.84, 0.86 and 0.97 with the 1.5 chord used before, which removed most of the lag at blade-vortex interaction frequencies.
- **Trailed vorticity.** Each blade trails a tip vortex carrying the peak circulation, the signed circulation of largest magnitude found over the whole span at element resolution, plus `num_trailers` &minus; 1 inboard trailers (one by default, at the root). The sheet outboard of the peak, which becomes the tip vortex, is carried by several filaments [as it rolls up](#roll-up-of-the-outboard-sheet). The inboard trailers lump the inboard sheet into equal radial bins between the root and the circulation peak, each released at its bin's centroid. All trailers leave from the blade state's positions, so they follow blade deflections. Together the inboard trailers return the tip vortex's circulation, so the blade's trailed circulation sums to zero. Inboard trailers start with a core of `inboard_core_radius` average chords and are convected like the tip vortex. An unloaded blade releases no circulation. Equal-width bins lump the inboard sheet's circulation, so opposite gradients within one bin cancel; for a non-monotonic distribution, more trailers are needed to keep the sheet's first moment.

The removed `legacy` model solved the Weissinger-L circulation of a 2&pi; section with semi-infinite trailers, scaled by one half because the vortex-wake tip vortex also acted on the blade and counted the near wake twice, and converted it to an effective angle with the airfoil's lift-curve slope, so the table's lift differed from the circulation's. It trailed only the tip vortex, from 1 &minus; r<sub>0</sub>/16. The comparisons with it below were made with the tagged version.

On the HART-II baseline case (trimmed to the measured thrust and hub moments, tip-vortex core `r_0` of 1.0 chord, no [fuselage](#fuselage), 40 revolutions; 18.3 kW measured):

| Airfoil data | Model | Power | &theta;<sub>0</sub> |
|--------------|-------|-------|------|
| C81 | `legacy` | 17.8 kW | 3.27&deg; |
| C81 | `near_wake` | 21.7 kW | 3.60&deg; |
| C81 | `near_wake`, tip vortex only (`num_trailers` 1) | 24.5 kW | 3.81&deg; |
| NeuralFoil, `n_crit` 9 (XFOIL default) | `near_wake` | 15.6 kW | 3.86&deg; |
| NeuralFoil, `n_crit` 4, Prandtl-Glauert + drag divergence | `near_wake` | 17.4 kW | 3.42&deg; |
| NeuralFoil, tripped at 5% chord, Prandtl-Glauert + drag divergence (the example's setting) | `near_wake` | 21.7 kW | 3.42&deg; |

These runs, and the studies below, are with a single rolled-up tip vortex (`sheet_filaments` and `chord_samples` 1), the old inflow scale and the lift tilted by the effective angle of attack, which overstates the power (by about 8% on this case today). The runs include the corrections to the prescribed flapping described under [HART-II Airloads and Noise](#hart-ii-airloads-and-noise), which moved the powers by at most 0.4 kW. The induced-power factors, and the near-wake angle, trailer and root-vortex studies below, are from before them.

The legacy model's closer C81 power comes from errors that cancel. Its induced power is below the momentum-theory minimum for this thrust (an induced-power factor &kappa; of about 0.6). The near-wake model gives &kappa; &asymp; 1.2, typical of free-wake codes, which leaves the C81 deck's fully turbulent profile power (about three quarters of the total) as the main source of the excess. With `r_0` of 0.85 it is 17.5 kW, and 16.9 kW with the fuselage the example also has. With `near_wake`, a near-wake angle of 24&deg;, 40&deg; or 80&deg; changes the power by under 0.4% at azimuth steps of 1&deg; and 0.5&deg;, and by under 0.1% in hover; going from 2 to 5 trailers changed it by under 0.3% before the corrections above. The root vortex matters, though: without it the tip vortex's circulation is never returned, and the power rises by 11%.

Python:
```python
blade.set_near_wake("near_wake", 40*math.pi/180, 2)   # model, angle (rad), num_trailers, inboard_core_radius, tolerance, max_iterations, shed_core_radius (chords), reversed_tip_vortex, sheet_filaments, chord_samples, far_wake_distance (chords)
```

C++:
```cpp
opencopter::NearWakeSettings nw;
nw.num_trailers = 3;
blade.set_near_wake(nw);
```

C:
```c
OC_NearWakeSettings nw = oc_near_wake_settings_default();
nw.num_trailers = 3;
oc_blade_geometry_set_near_wake(blade, &nw);   /* 0 on success */
```

### Roll-Up of the Outboard Sheet

A blade does not trail a tip vortex but a sheet, from the circulation peak to the tip, that winds up into one over about a revolution. A blade that meets it earlier meets a spread of vorticity, and it is the outermost part, which leaves at the tip, that starts highest and moves in over the rest. `sheet_filaments` filaments (4 by default) carry the sheet, each with an equal share of the drop in circulation from the peak to the tip, and one more carries a reversed tip's (below).

At each step the sheet just released is cut into 64 particles and their motion under their own velocity is followed for two revolutions, or the length of the wake if that is shorter, in the plane of the blade's span and the shaft [[15](#ref-15)]. That gives how the centre of each filament's share moves and how far the share spreads about it, which goes into the filament's core: r<sub>c</sub><sup>2</sup> = r<sub>0</sub><sup>2</sup> + (rms radius)<sup>2</sup>, before viscous growth. This motion is added to the filaments' convection. The calculation is two-dimensional: the curvature of the wake, the other blades' vortices and the stretching of the sheet are left out. It has no constants to fit, conserves the sheet's circulation and first moment, and takes a small part of the run time.

At speed the tip of the advancing blade can be loaded the other way from the rest of the blade (by more than 2% of the circulation peak, here). The sheet between the peak and the reversed extreme then carries more than the peak circulation, and that from the extreme to the tip has the opposite sign: the blade trails a pair of opposite vortices, as the test's PIV shows for HART-II's MN and MV. The last filament carries the second one, and has no circulation elsewhere.

With `sheet_filaments` 1 the blade trails a single tip vortex with the peak's circulation from the centroid of the outboard sheet, as if it had rolled up at once, and `reversed_tip_vortex` (true or false, off by default) adds the reversed one. That vortex starts too far inboard: on HART-II's advancing side at about 0.8&ndash;0.85R against 0.97&ndash;1.00R for the youngest in the PIV.

The wake trajectories in `results.mat` are those of the outermost filament. The blade-vortex interaction records are for the whole sheet, at its centre.

### Vortices Close to a Blade

A blade's lift does not follow the velocity at one point of its chord when a vortex passes within a chord or so. The trailed vortices' velocity is taken at `chord_samples` points across the chord (4 by default). The quasi-steady lift follows its mean with thin-airfoil theory's weights, which for a gust that varies linearly along the chord is its value at three-quarter chord, and the rate of change of its (1 &minus; &xi;<sup>2</sup>)-weighted mean M gives the noncirculatory lift, C<sub>l</sub> = 2&pi;(b/U<sup>2</sup>) dM/dt, with b the semichord across the quarter-chord line and U the section's velocity in the plane of the disk, u<sub>t</sub>. It is added to the section's lift, not to its circulation. The direction of the lift follows a third mean, over the bound vorticity of a section at an angle of attack, with the weight (1 &minus; &xi;)/&radic;(1 &minus; &xi;<sup>2</sup>): its value at the quarter chord for a linear gust. The shed wake, the wings, the fuselage and the freestream act at the quarter chord. The lag of the circulatory lift comes from the shed wake. With 1 the velocity is that at the quarter chord, and there is no noncirculatory part; the vortex core then has to stand in for the chord, and has to be fitted to each case.

To save time, trailed elements farther than `far_wake_distance` average chords (6 by default) from a section, a wing or a fuselage panel act once for the whole chord, with the sheet's filaments lumped at their centre. On HART-II that changes the loads by less than 0.1% and saves more than half of the run time. `Infinity` never lumps them.

```json5
near_wake: {sheet_filaments: 1, chord_samples: 1, far_wake_distance: Infinity},   // the model without either
```

Limitations of the circulation models:

- **Lifting line in stall.** Past stall the table slope is negative, and the coupled lifting-line equations can have more than one solution. The Newton solve finds the one nearest the previous step's, or failing that the one nearest the sections' uncoupled loads, and failing both it decouples the separated sections (see *Failed solves*). The lifting line is not a model of separated flow, and deep-stall loads from it are approximate. At high advance ratio this is common: with inflow, the sections next to the reverse-flow boundary meet the air at near 90&deg;, past stall on either side, and at the root a strong inboard trailer can hold a few sections on the attached branch while their neighbours are separated. Over the H-34 points of `oc_fly/example/h34` (&mu; 0.46&ndash;1.05, C81 sections, trimmed to zero flapping), 28% of blade-steps decoupled sections before false solutions were looked for, 3.3 of 48 on average; a few decoupled the whole blade. Where it was checked, the loads agreed to 0.2% with a run that kept each failed solve's last iterate. HART-II never needs it, and its results are unchanged.
- **Sections switching off.** The threshold below which a section carries no circulation is a step, not a ramp. As the reverse-flow boundary crosses a section, the blade lift jumps by about 0.3% on a 48-element blade, and less on finer grids.
- **Inboard-trailer binning.** The inboard trailers bin the sheet into equal radial widths. For a distribution with more than one extremum, opposite gradients in one bin cancel. In a test with a secondary peak 60% of the main one, one inboard trailer misplaced the sheet's first moment by 4% of R&Gamma;<sub>peak</sub> and gave an RMS induced-velocity error of 90% of the peak, against 0.2% and 3.5% with eight trailers. For a monotonic distribution the first moment is exact with any number of trailers.
- **No free wake.** Wake filaments are convected by the freestream, the dynamic-inflow velocity of every rotor, the wings and the fuselage, not by their mutual induction. Two things are exceptions: the two-dimensional [roll-up of each blade's own sheet](#roll-up-of-the-outboard-sheet), and the `hybrid` option of the [parameters](#parameters-file), with which the first rotor's vortices move the second rotor's trailed wake.
- **Sensitivity to the near-wake settings.** Changed one at a time on HART-II BL and MV, OLS and two Caradonna&ndash;Tung points: five trailers instead of two, or a near wake of 24&deg; or 80&deg; instead of 40&deg;, move the mean noise by at most 0.3 dB and the hover thrust by at most 1%; five trailers take about 40% longer. A shed-wake core of 1.5 chords instead of 0.25 makes HART-II's advancing side 1.4 dB (BL) and 2.9 dB (MV) louder, closer to the measurement, but takes the OLS noise error from 1.4 to 2.7 dB RMS and lowers the correlation of HART-II's 10&ndash;50/rev airloads, and it does not follow Theodorsen's function. The defaults stand.
- **No dynamic stall.** The airfoil tables are read as steady at every angle.
- **Validation range.** With the outboard sheet, the chordwise samples and one vortex core of 0.2 chord for all of them, the model has been compared with the three HART-II descent cases, the AH-1/OLS rotor, the [Caradonna&ndash;Tung](#caradonnatung-rotor-in-hover) and Harrington rotors in hover and the H-34 at high advance ratio; the sections below give the results. In hover the thrust is within &minus;11% to &minus;1% of Caradonna and Tung's, and the torque within &minus;8% to &minus;1% (single) and &minus;3% to +8% (coaxial) of Harrington's: the tip vortex descends and contracts too slowly. A vortex that strikes a body is not modelled, and the ROBIN example needs a core of 0.85 chord for it (see [ROBIN Fuselage Pressures](#robin-fuselage-pressures)).
- **Chordwise samples in reverse flow.** The weights across the chord are those of flow from the leading edge, on the reversed sections too, and the noncirculatory gust lift is left out where u<sub>t</sub> is below 0.1 of the tip speed, which includes all the reversed sections, and in the first step.

## OC Fly
OC Fly is a python front-end for OpenCOPTER. It takes input files in the form of JSON describing a vehicle configuration and flight conditions. OC Fly can be run in parallel using MPI, running one input case per provided core.

### OC Fly Dependencies

OC Fly has the following dependencies:
- Numpy
- Scipy
- mpi4py
- json5
- wopwopd, our PSU-WOPWOP coupling library: the submodule `oc_fly/dependencies/wopwopd`, built with the same `library-python<version>` configuration. Every run imports it, with or without noise. `build_linux.sh` builds it

These can be installed through your package manager, pip, or an anaconda distribution. A [fuselage](#fuselage) read from an OpenVSP model also needs OpenVSP's Python module, `openvsp`, which comes with OpenVSP: in its folder, `pip install ./python/openvsp_config ./python/degen_geom ./python/utilities ./python/openvsp`.

### Command Line

```
	python3 oc_fly/oc_fly --aero --acoustics -input_geom GEOMETRY.json5 [-input_param PARAMETERS.json5]
```

| Option | Description |
|--------|-------------|
| `-input_geom FILE` | The [geometry file](#geometry-file) |
| `-input_param FILE` | The [parameters file](#parameters-file), in place of the `parameter_file` that each aircraft names |
| `-case_file FILE` | In place of `-input_geom`, a JSON list of geometry files to run |
| `-aircraft NAME ...`, `-flight_condition NAME`, `-ci INDEX` | Run only these aircraft, this flight condition, or the condition at this index |
| `--aero` | Compute the aerodynamics. Without it, the `results.mat` of an earlier run is read |
| `--acoustics` | Run PSU-WOPWOP (`wopwop3` on the PATH). `-fs` runs it for the full system only |
| `-observer_param FILE`, `-acoustics_param FILE` | The observers and the PSU-WOPWOP settings, in place of the condition's `observer_file` and `acoustics_file` |
| `-v SPEED` | Overrides `V_inf`, m/s. The length of the wake is still set from the file's |
| `-r REVOLUTIONS` | Overrides `post_conv_revolutions` |
| `-ws`, `--blades` | Write `vtu` files of the wake and the blades. See [ParaView Output](#paraview-output) |
| `--vtu_results` | Write the `inflow_slices` and `wake_slices` of the parameters' `results` |
| `--hybrid` | Turn on `hybrid` for every flight condition |

### Geometry File

The geometry file is a JSON5 array of aircraft, so one file can hold several vehicles. Each aircraft is a tree of frames. A `rotor` frame turns with the rotor, `connection` frames place and rotate what is under them (hubs, hinges, tilt mounts), and `blade` frames carry the blades. Parts used more than once are defined once, in the aircraft's `components` and `blades` lists, and placed with `{ref: "name"}`. The four-bladed ROBIN rotor of `oc_fly/example/robin`:
```JSON5
[
	{
		name: "robin",
		type: "aircraft",
		parameter_file: "robin_params.json5",
		children: [
			{
				type: "rotor", name: "Main Rotor", radius: 0.8606,
				origin: [0, 0, 0], axis: [0, 0, 1], axis_angle_function: "constant",
				children: [
					{type: "connection", name: "blade attach 0", axis: [0, 0, 1], axis_angle: 0, children: [{ref: "pitch hinge"}]},
					{type: "connection", name: "blade attach 1", axis: [0, 0, 1], axis_angle: 90, children: [{ref: "pitch hinge"}]},
					{type: "connection", name: "blade attach 2", axis: [0, 0, 1], axis_angle: 180, children: [{ref: "pitch hinge"}]},
					{type: "connection", name: "blade attach 3", axis: [0, 0, 1], axis_angle: 270, children: [{ref: "pitch hinge"}]}
				]
			}
		],
		components: [
			// The blade frame starts at the root cutout: 0.24 x 0.8606 m.
			{type: "connection", name: "pitch hinge", origin: [0.2065, 0, 0], axis: [-1, 0, 0], children: [{ref: "robin_blade"}]}
		],
		blades: [
			{
				type: "blade", name: "robin_blade", r_c: 0.24, AR: 12.98, theta_tw: -6.08,
				airfoils: [{type: "neuralfoil", extent: [0.24, 1.0], naca: "0012", thickness: 0.12}]
			}
		]
	}
]
```

Fields of an aircraft:
| Field | Description |
|-------|-------------|
| ```name``` | Name of the vehicle. A directory with this name holds its output |
| ```type``` | ```"aircraft"``` |
| ```children``` | The frames attached to the aircraft |
| ```components```, ```blades```, ```rotors```, ```wings``` | Optional. Named parts, placed with ```{ref: "name"}``` |
| ```include``` | Optional. Files whose ```components```, ```rotors```, ```blades``` and ```wings``` are added to these, as in `tilter_lifter` |
| ```parameter_file``` | Optional. The parameters file, used when oc_fly is given no ```-input_param``` |
| ```cases``` | Optional. Names of the flight conditions to run this aircraft at; by default all of them |
| ```vsp``` | Optional, instead of ```children```. An OpenVSP model to build the aircraft from, with ```airfoil_definition``` (below) |

Fields of every frame:
| Field | Description |
|-------|-------------|
| ```type``` | ```"rotor"```, ```"connection"```, ```"blade"``` or ```"wing"``` |
| ```name``` | Name, used by ```ref```, by the ```motion``` and ```trim_frame``` of the parameters, and in the output |
| ```origin``` | Optional, default ```[0, 0, 0]```. Position in the parent frame, m (x aft, y starboard, z up in the aircraft's frame) |
| ```axis```, ```axis_angle``` | Optional. A fixed rotation of the frame about ```axis``` (in the parent frame), degrees. A `rotor` frame's is replaced by its rotation, so tilt a rotor with a `connection` above it. Each frame directly under a `rotor` needs an ```axis_angle``` and holds one blade |
| ```axis_angle_function``` | Needed by a frame that a ```motion``` drives: ```"constant"``` (steady rotation), ```"fourier"``` (prescribed harmonics) or ```"static"``` (a fixed angle, set in the parameters) |
| ```children``` | Optional. Frames under this one |

A `rotor` also has a ```radius``` (m). Rotation is set by the ```omega``` of its ```motion``` in the parameters file; a negative ```omega``` turns it clockwise seen from above.

**Where the blade starts.** A blade's sections lie at (r &minus; r<sub>c</sub>)R along its frame's x axis, so the chain of frames from the rotor to the blade must put the blade frame at r<sub>c</sub>R from the shaft: through hinge offsets, as in the example, or the blade's own ```origin```. A blade frame at the hub puts every section inboard of the radius its r says, and the rotor then needs far more pitch for its thrust (ROBIN in hover needed 23&deg; instead of 10&deg;). oc_fly prints a warning when a blade frame is more than 0.02R away from r<sub>c</sub>R.

Fields of a blade:
| Field | Description |
|-------|-------------|
| ```r_c``` | Root cutout over R, where the blade frame starts and the sections begin |
| ```AR``` | R over the chord, for a constant chord. Or ```c```: the chord over R at even stations from r<sub>c</sub> to the tip, linearly interpolated (at least seven) |
| ```theta_tw``` | Linear twist, degrees from r<sub>c</sub> to the tip, zero at 0.75R. Or ```twist```: degrees at even stations from r<sub>c</sub> to the tip |
| ```x``` | Optional. Quarter-chord offset over R along the blade frame's y at even stations, for sweep: negative aft, whichever way the rotor turns (oc_fly mirrors the blades of a clockwise rotor; the library's own convention is positive aft for clockwise rotation). With ```r```, a list as long, the radii over R of ```x```, ```c``` and ```twist```; without ```x```, ```r``` is ignored |
| ```airfoils``` | Array of ```Airfoil``` objects, each covering a spanwise extent of the blade |
| ```tip_relief``` | Optional. Transonic tip relief for drag, used by the drag-divergence correction and by C81 drag lookups: ```true``` for the standard relief (a Mach decrement of 0.08 at the tip, over one chord), or ```{"dmach": 0.08, "chords": 1.0}``` |
| ```yawed_flow``` | Optional, default ```"off"```. How the spanwise flow acts on the sections (see [Yawed Flow](#yawed-flow)): ```"friction"``` (or ```true```), skin friction along the whole in-plane velocity |
| ```root_drag``` | Optional. Non-lifting root end from ```r_start``` (over R) to the first section (see [Root End Drag](#root-end-drag)): ```{"r_start": 0.08, "c_d": 0.04}```, with an optional ```chord``` over R (default the first section's) |
| ```near_wake``` | Optional. Bound-circulation model (see [Bound Circulation and Near Wake](#bound-circulation-and-near-wake)): ```{"model": "near_wake", "angle_deg": 40, "num_trailers": 2, "inboard_core_radius": 1.5, "shed_core_radius": 0.25, "reversed_tip_vortex": false, "sheet_filaments": 4, "chord_samples": 4, "far_wake_distance": 6, "tolerance": 1e-8, "max_iterations": 50}```, every key optional; for the sheet, the reversed tip vortex, the samples and the distance see [Roll-Up of the Outboard Sheet](#roll-up-of-the-outboard-sheet) and [Vortices Close to a Blade](#vortices-close-to-a-blade) |

Each ```Airfoil``` object has an ```extent``` (```[r_start, r_end]```, non-dimensional radius; the first starts at the root, and a start inboard of r<sub>c</sub> is taken as r<sub>c</sub>), a ```thickness```, a ```type``` and the fields that type needs:
| Type | Fields |
|------|--------|
| ```"C81"``` | ```filename```: the C81 deck |
| ```"aerodas"``` | ```xfoil_polar```: an XFOIL polar, extended post stall by AERODAS |
| ```"thinaf"``` | None: thin airfoil theory |
| ```"neuralfoil"``` | ```coordinates```: a Selig-format coordinate file, or ```naca```: a 4-digit code such as ```"0012"```. Optional: ```xtr``` (transition location on both surfaces, default 1: free transition), ```xtr_upper```, ```xtr_lower```, ```n_crit``` (default 9), ```model_size``` (default ```"xlarge"```), ```reference_reynolds``` (default 10<sup>6</sup>), ```table_alpha_step_deg``` (default 0.1), ```table_n_re``` (default 48) |

A ```type``` not in the table is taken as thin airfoil theory, with a printed message.

Fields of a wing:
| Field | Description |
|-------|-------------|
| ```num_wing_parts```, ```span``` | The number of parts and the total span, m |
| ```avg_chord```, ```root_chord```, ```tip_chord``` | Optional. Chords, m. ```avg_chord``` defaults to a tenth of the span of a part, and the other two to ```avg_chord``` |
| ```LE_sweep```, ```TE_sweep``` | Optional, default 0. Sweep of the edges, radians |

File names are taken relative to the geometry file's directory; a C81 deck or NeuralFoil coordinate file not found there is taken as given, relative to the working directory.

Any airfoil can also have a ```compressibility``` field (see [Compressibility Corrections](#compressibility-corrections)):
```JSON
"compressibility": "prandtl_glauert_drag_divergence"
```
for Prandtl-Glauert lift scaling plus drag divergence with the standard constants, or
```JSON
"compressibility": {
	"prandtl_glauert": true,
	"reference_mach": 0.0,
	"stall_taper_deg": 5.0,
	"drag_divergence": {"m_dd0": 0.76, "k_alpha": 1.35, "k_dd": 30.0, "m_dd_floor": 0.3}
}
```
where ```drag_divergence``` may also be ```true``` (the standard constants) or ```false``` (the default). Prandtl-Glauert defaults to on, except for C81 decks, which already carry their Mach dependence and refuse it. A deck measured or computed across Mach numbers already contains its drag rise, so the `prandtl_glauert_drag_divergence` preset is refused for C81 decks; for a deck tabulated at low Mach only, `{"drag_divergence": true}` adds it explicitly. For example, NeuralFoil on the HART-II section with both corrections and tip relief:
```JSON
"tip_relief": true,
"airfoils": [
	{
		"type": "neuralfoil",
		"extent": [0.22, 1.0],
		"coordinates": "polars/HART2_NACA23012mod.dat",
		"compressibility": "prandtl_glauert_drag_divergence",
		"thickness": 0.12
	}
]
```
For blades built from OpenVSP, the same ```airfoils```, ```tip_relief```, ```yawed_flow```, ```root_drag``` and ```near_wake``` fields go in each entry of the aircraft's ```airfoil_definition``` array, with ```rotor```, the name of the rotor's frame.

### Parameters File
The parameters file has a field for the computational parameters and one for the flight conditions, with an optional third, ```results```, for more output. A file for an aircraft with two rotors, `Rotor_0` and `Rotor_1`:
```JSON
{
  "computational_parameters": {
    "d_psi": 1.0,
    "spanwise_elements": 48,
    "shed_history_angle": [45.0, 45.0],
    "shed_release_angle": 1.0,
    "wake_trail_distance": [4, 4],
    "r_0": [0.2, 0.2],
    "convergence_type": "wake",
    "convergence_criteria": 1.0e-4,
    "post_conv_revolutions": 2
  },
  "flight_conditions": [
    {
      "name": "cruise",
      "aoa": 0.0,
      "density": 1.125,
      "sos": 343,
      "V_inf": 30.0,
      "c_t": [0.005, 0.005],
      "collective": [5.06, 5.06],
      "motion": [
        {"frame": "Rotor_0", "blade_element_func": "rotation", "omega": 109.12},
        {"frame": "Rotor_1", "blade_element_func": "rotation", "omega": -109.12}
      ]
    }
  ]
}
```

The ```computational_parameters``` object has the following fields. Those not marked optional must be given.
| Field | Description |
|-------|-------------|
| ```d_psi``` | The azimuth angle, degrees, the fastest rotor turns in a time step |
| ```spanwise_elements``` | The number of spanwise elements of the blade. This will be rounded up to the nearest multiple of 8 |
| ```shed_history_angle``` | An array with one value per rotor. The age, degrees azimuth, to which the shed wake is kept |
| ```shed_release_angle``` | The azimuth angle, degrees, between releases of a shed filament; at least ```d_psi``` |
| ```r_0``` | An array with one value per rotor. The initial core radius of the tip vortices, average chords |
| ```wake_trail_distance``` | Optional, default 4 for each. An array with one value per rotor. How far the wake is kept downstream, rotor radii; it is lengthened to pass the rotors behind it, and is at least one revolution |
| ```convergence_type``` | Optional, default `"wake"`. ```"wake"```: run until the wake repeats; ```"trim"```, until the thrust and hub moments of every rotor do; ```"run_for"```, for the number of revolutions in the flight condition's ```run_for``` |
| ```max_revolutions``` | Optional, default 200, or three times the wake's length and six more if that is longer. A ```"wake"``` or ```"trim"``` run that has not converged by then says so in its log and goes on to the results |
| ```convergence_criteria``` | The change over a revolution below which the run has converged. For ```"wake"```, the root-mean-square change of the height of the tip vortex of each rotor's first blade. It is not tested before the wake is full and two revolutions more. Needed with ```"run_for"``` too |
| ```wake_convergence_orientation``` | Optional, default ```"z"```. The coordinate that the ```"wake"``` test compares |
| ```convergence_rotor```, ```convergence_rev_multiple``` | Optional. The index of the only rotor the ```"wake"``` test looks at, by default all; and the revolutions between tests, default 1 |
| ```post_conv_revolutions``` | Optional, default 2. The revolutions run and saved after convergence |
| ```a1``` | Optional, default 6.5&times;10<sup>&minus;5</sup>. Squire's constant of the vortex cores' growth |
| ```trackBWIevents``` | Optional, default ```false```. Record blade-wake interactions, in `blade_*_bwi.dat` files. Only PSU-WOPWOP's `BRRC_BWI` branch reads them. Interactions nearly perpendicular to the blade are kept, and the first one of each vortex is left out |
| ```trim_algo``` | Optional. ```"he"``` (the default) or ```"lympany"```. A flight condition's own value is used first |
| ```span_elements```, ```chord_elements``` | Optional, default 8 and 4. The lattice of the wings. Wings given in the geometry file, rather than by OpenVSP, need the defaults |

The ```flight_conditions``` field is an array of ```flight_condition``` objects that have the following fields:
| Field | Description |
|-------|-------------|
| ```name``` | Name of the condition. Its output goes in a directory with this name |
| ```aoa``` | The angle of attack of the aircraft, degrees, positive nose up |
| ```density```, ```sos```, ```V_inf``` | The density of the air (kg/m<sup>3</sup>), the speed of sound and the freestream velocity (m/s) |
| ```motion``` | The motions of the frames, below. Each rotor needs one with its speed, in any order |
| ```c_t``` or ```T``` | Optional. An array of thrust coefficients, or thrusts (N), to trim each rotor to |
| ```collective``` | Optional, default 3. An array of collective pitches, degrees, one per rotor. Held without ```c_t``` or ```T```, and the starting point of the trim with them |
| ```c_mx``` and ```c_my```, or ```Mx``` and ```My``` | Optional. Arrays of hub moment coefficients, or moments (N m), to trim the cyclic pitch to. They need ```moment_trim_const```, an array of the trim's coupling constant |
| ```trim_mode``` | Optional. ```"collective"``` (the default) trims each rotor's collective. ```"shared_collective"``` trims one collective for each group of rotors in ```collective_groups```, to the force along the axis ```collective_force_components``` gives, and ```"rpm"``` the speed of each group. Cyclic and 3/rev pitch and the elastic twist act in ```"collective"``` only |
| ```trim_frame``` | Optional. The name of the pitch hinge's frame. It has no effect now: the pitch is applied at each blade |
| ```run_for``` | The revolutions of a run with ```convergence_type: "run_for"```, rounded up to whole ones |
| ```initial_phase``` | Optional, default 0. An array of the azimuth each rotor starts at, degrees |
| ```r_0``` | Optional. In place of the computational parameters' for this condition |
| ```theta_3```, ```psi_3``` | Optional. Amplitude and phase of a 3/rev pitch, degrees |
| ```hybrid``` | Optional, default ```false```. The trailed vortices of the first rotor, in place of its inflow model, move the trailed wake of the second |
| ```observer_file```, ```acoustics_file``` | Optional. The observers and the PSU-WOPWOP settings for the noise, relative to the parameters file |
| ```theta_1c```, ```theta_1s``` | Optional. Arrays of cyclic pitches, in degrees, one per rotor, in the rotor's own blade azimuth: &theta; = &theta;<sub>0</sub> + &theta;<sub>1c</sub> cos &psi; + &theta;<sub>1s</sub> sin &psi;. Held when the hub moments are not trimmed, and the starting point when they are |
| ```inflow_model``` | Optional. The far-field inflow model that convects the wake: ```huang_peters``` (the default) or ```null_inflow```. One value, or an array with one per rotor |
| ```elastic_twist``` | Optional. A prescribed elastic twist for the blades of one or more rotors, added to each section's geometric twist (the solver's structural state is not changed; this is an input, not a structural model). A list of objects ```{"rotor": "<rotor frame name>", "cos": [&theta;<sub>e0</sub>, &theta;<sub>e1c</sub>, ...], "sin": [&theta;<sub>e1s</sub>, ...]}```, in radians at the tip: &theta;<sub>e</sub>(r, &psi;) = (r/R)(&theta;<sub>e0</sub> + &theta;<sub>e1c</sub> cos &psi; + &theta;<sub>e1s</sub> sin &psi; + ...), with &psi; the standard azimuth (0 downstream), positive nose up. With ```"r_start"``` (over R, default 0) the twist is zero inboard of it and linear from there to the tip. With ```"blade"``` (from 0) an entry is for that blade alone; the entries for a blade add up |
| ```inflow_order``` | Optional. The order of the ```huang_peters``` inflow as ```[Mo, Me]```, the highest harmonics of its odd (pressure) and even (mass source) terms, each from 1 to 8; or an array with one pair per rotor. The default is ```[4, 2]```, or ```[2, 1]``` for a two-bladed rotor. See [Inflow Order](#inflow-order) |
| ```inflow_in_plane``` | Optional, default ```false```. One value, or an array with one per rotor. When ```true``` the wake is convected with the in-plane (radial and azimuthal) components of the ```huang_peters``` induced velocity as well as the axial one. With the streamtube map, a rotor without it set takes it in hover, climb and slow descent (see [Streamtube Map](#streamtube-map)). See [In-Plane Inflow](#in-plane-inflow) |
| ```inflow_thrust_scaled_loads``` | Optional, a bool, or an array with one per rotor. When ```true```, the default for ```huang_peters``` rotors, each rotor's field is scaled to the rotor's thrust; ```false``` gives the old scale, 2/&pi; of that. See [Field Strength](#field-strength) |
| ```inflow_streamtube``` | Optional, default ```true``` for ```huang_peters``` rotors. One value, or an array with one per rotor. When ```true``` the ```huang_peters``` field below each disk is mapped into the streamtube that the rotor's own tip vortices bound, and ```inflow_in_plane``` and ```inflow_thrust_scaled_loads``` that are off, and the other rotors' through-flow, apply with the map. For hover, climb and slow descent; it fades out between 5&deg; and 15&deg; of wake skew and in fast axial flow, so in forward flight and on a cruising propeller the model is as without it. ```false``` gives the model without the map. See [Streamtube Map](#streamtube-map) |
| ```fuselage``` | Optional. A fuselage in the flow of the rotors, from its surface. See [Fuselage](#fuselage) |

If multiple ```flight_condition```s are specified, oc_fly will simulate each one.

An entry of ```motion``` has the ```frame``` it moves, by name, and a ```blade_element_func```: ```"rotation"``` for a rotor, with its speed ```omega``` in rad/s, positive counter-clockwise seen from above and negative clockwise; ```"flapping"``` or ```"pitching"``` for a hinge, with the harmonics of its angle in radians, ```cos``` from the mean up and ```sin``` from 1/rev up. A frame whose ```axis_angle_function``` is ```"static"``` takes an ```angle``` in degrees. For an aircraft from OpenVSP, the entry gives the ```axis_angle_function``` of a frame that is not a rotor.

Setting `results: {blade_load_history: true}` adds every blade's spanwise loads over the output revolutions to `results.mat`: `blade_load_dC_T` and `blade_load_dC_Db` (rotor &times; blade &times; step &times; element; the normal force and the in-plane force, positive against the rotation, per unit r/R, normalised by &rho;&pi;R<sup>2</sup>(&Omega;R)<sup>2</sup>), `blade_load_azimuth` (rotor &times; blade &times; step, radians, 0 with the blade pointing **upstream**: 180&deg; from the usual azimuth), `blade_load_r` (rotor &times; element), `blade_load_dC_R` (the spanwise force, outward, normalised as dC<sub>T</sub>; on an unswept blade zero without [yawed flow](#yawed-flow)), `blade_load_totals` (rotor &times; blade &times; step &times; 5: each blade's C<sub>T</sub>, in-plane force against the rotation, spanwise force, and moments about the hub of the normal and in-plane forces, with that of the spanwise force at a swept quarter chord's offset, including the [root end](#root-end-drag), which the spanwise arrays leave out), and the section velocities `blade_load_u_t`, `blade_load_u_p` and `blade_load_u_r` (on &Omega;R, u<sub>p</sub> positive down through the disk, u<sub>r</sub> outward along the span) with the effective angle of attack the polar is read at, `blade_load_aoa_eff` (radians). From them a script can form hub loads the rotor state does not carry, such as the in-plane H and Y forces or the flap-hinge moments.

#### ParaView Output

`-ws` writes the last revolutions of a run to `vtu` files for ParaView, if OpenCOPTER was built with VTK: the blades, and in separate files for each blade the outermost filament of the tip vortex (`wake_*`), the other trailed filaments (`wake_inboard_*`: the inboard trailers from the root out, then the rest of the outboard sheet and the reversed tip vortex) and the shed wake (`wake_shed_*`). A [fuselage](#fuselage) is in `fuselage_<step>.vtp`, with or without VTK, with its pressure coefficient `Cp`, the mean over the files and the difference from it (`Cp_mean`, `Cp_fluctuation`), and the velocity on its surface. `--blades` sets how the blades are drawn:

| `--blades` | Files | Content |
|---|---|---|
| `line` | `rotor_<rotor>_<step>.vtu` | The lifting lines, as the aerodynamics sees the blades |
| `surface` | `rotor_surface_<rotor>_<step>.vtu` | The blades' surfaces, with their chord, airfoil, pitch, twist and flapping. Each section's loads are repeated around it |
| `both` | both | The default |

The surface is only for drawing. An airfoil's shape comes from its `coordinates` or `naca`; one with neither, such as a C81 deck, is drawn as a NACA 00xx of its `thickness`, and either key can be added to it to draw the right shape. From Python, `build_base_vtu_rotor_surface` and `write_rotor_surface_vtu` do the same for any section shapes; C and C++ have matching functions.

### Steady and Unsteady Field

The Huang&ndash;Peters field convects the wake. It is the sum of two parts:

- **The field of the steady loads**, the pressure terms averaged over the last revolution. In the linear theory of the actuator disk [[16](#ref-16)] this field has an exact solution, everywhere and at any wake skew [[17](#ref-17)]. It is evaluated from a closed form of that solution and not from the model's series (`inflow/huangpeters/linearfield.d`; [theory](pyhtml/theory.rst)).
- **The field of the rest of the loads**, their change over a revolution, from the model's states as described under [Inflow Order](#inflow-order).

Against the pressure gradient integrated along the streamlines by brute force, for single pressure terms at order (4, 2), the RMS error of the axial velocity at points 0.03 to 0.15 R from the disk, as a fraction of its RMS:

| | Steady loads, series (before) | Steady loads, closed form | Loads at 1, 2 and 4 per revolution, series |
|---|---|---|---|
| Axial flow | 1&ndash;4% | 0.2&ndash;0.5% | 15&ndash;20% |
| &mu; = 0.06 | 16&ndash;17% | 0.3% | 22&ndash;28% above the disk, 51&ndash;88% below |
| &mu; = 0.15 | 15&ndash;20% | 0.2&ndash;0.3% | 53&ndash;88% above, 94&ndash;166% below |
| &mu; = 0.25 | 16&ndash;21% | 0.3&ndash;0.5% | 27&ndash;106% above, 48&ndash;188% below |

The table is of three of the terms, (0, 1), (1, 2) and (2, 3). The closed form is an integral over a circle, taken as a sum over 64 angles. The part of it that the wake carries is summed by residues where the streamline does not cross the disk, and the error the sum makes outside the disk, near its plane, is taken out by a short integral of its own. Against 16384 angles, with each of the nine terms of order (4, 2) alone, the RMS error of the worst term is:

| Wake skew | 60&deg; | 80&deg; | 88&deg; | 89&deg; | 90&deg; |
|---|---|---|---|---|---|
| Over the disk, 0.05 to 0.15 R from it | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% |
| 1.1 to 2.5 R downstream, within 0.3 R of the plane | 0.5% | 0.1% | 0.2% | 0.2% | 0.3% |
| Under and behind the disk's side edges, where the tip vortices trail | 0.6% | 0.5% | 1.0% | 0.9% | 1.1% |
| All round, 0.002 to 0.01 R from the plane | 0.4% | 0.5% | 0.8% | 0.9% | 1.2% |

These are the larger of the axial and the in-plane error; those of the terms to n = 3, which hold most of the load, are 0.7% at most. In axial flow it is as good, but for the terms of the highest order far outside the wake, whose velocity is next to nothing there.

So the steady field is accurate to about 1%, and the unsteady field is good near axial flow but poor in forward flight, where it is what the model gave before. Loads that change slowly, over ten revolutions or more, are within about 4&ndash;18%, except above the disk at &mu; = 0.06 (26%); over four revolutions 10&ndash;37%, since the average lags them by half a revolution.

On the disk the field is also within 0.6%, strength included, of the formulas of Mangler and Squire [[16](#ref-16)] for two axisymmetric loadings, from axial to edgewise flow (a unit test). What else differs from the published Huang&ndash;Peters model is listed in the [theory manual](pyhtml/theory.rst), under Differences from the Published Model.

The blades' lift is a pressure jump across the disk and loads only the pressure terms. Until this was corrected it also loaded the mass-source terms (m + n even), which stand for a flow out of the disk that lift does not make.

Some results against measurement got worse with these two corrections, HART-II's noise in MN and MV above all (see [HART-II Airloads and Noise](#hart-ii-airloads-and-noise)). The field is the right one for the loads and wake shape the linear theory assumes, a straight wake that does not roll up, so the earlier agreement came in part from errors that cancelled, and something else is still missing.

### Inflow Order

The order of the Huang&ndash;Peters model sets how sharply it resolves the blades. Below the disk the field of the unsteady loads depends on the loads of the past: they reach a point a distance s down the wake after s/V, with V the model's mass flow parameter (twice the mean inflow in hover), and on the adjoint states, which are marched back in time at every step, from three revolutions ahead of the present with the last revolution's loads repeated ([[18](#ref-18)], Eq. (3.27); [[19](#ref-19)], Eq. (4.41)). The unit tests compare the field of unsteady loads with the linear momentum equation integrated along the streamlines (`scripts/huang_peters_unsteady_reference.py` computes the reference values). At order (4, 2), for a load turning once per revolution at a mass flow parameter of 0.06, the axial velocity is within about 15% of the amplitude of the unsteady velocity and the in-plane components within about 30&ndash;45%, and weak in-plane components are not resolved. For a load switched on, the axial velocity is within about 6%, and for a slow variation of thrust in hover, within about 5%.

- **Hover.** With the [streamtube map](#streamtube-map), the default, keep the default order: the map sets the field below the disk from its azimuthal mean. The result still depends on the order: on the Caradonna&ndash;Tung rotor at 8&deg; C<sub>T</sub> is 0.00407 at `[2, 1]` and 0.00366 at `[6, 4]`, against 0.00459 measured, with the tip vortex 0.070 and 0.073 R down at a wake age of 180&deg;, against 0.087 R. Without the map, use `[6, 4]` or higher: with two blades `[2, 1]` does not resolve the tip vortex's slow descent before the next blade passes (0.167 R down at 180&deg;, against 0.099 R with `[6, 4]`).
- **Forward flight.** Keep the default with two blades. At a wake skew near 90&deg; a few states resolve the field of loads at the blade passage frequency poorly, and the higher states kink the wake: on the AH-1/OLS rotor at &mu; = 0.164, with the series for the steady loads too, a tip vortex departs from its smoothed path by up to 0.14 chords with `[2, 1]`, 1.7 with `[4, 2]` and 2.6 with `[6, 4]`.
- **Time step.** The states, and the adjoint states behind the field below the disk, are stepped with the trapezoidal rule. It holds at any step, unless the flow itself makes the states grow, and while the mean inflow is steady its error falls with the square of the step (the matrices are those of the start of the step, so while the mean inflow changes, as in a transient, only in proportion to it): for a load that turns n times a revolution it follows (n &times; step)&sup2;/12, with the step in radians. On the model's own equations at order `[4, 2]`, over advance ratios up to 0.45, the states are within about 0.2% at 4 per revolution and 0.5% at 8 with 1&deg; steps, within 0.6% and 2% with 2&deg;, and within 4% and 11% with 5&deg;, for the worst distribution of the load over the disk. The rest of the simulation, the wake and the loads, can need a shorter step than the inflow does.

The wake is taken as straight and moving at the present V, so the delay does not include its acceleration below the disk, and fast manoeuvres are approximate.

### In-Plane Inflow

The Huang&ndash;Peters model normally supplies only the induced velocity along the rotor axis. With `inflow_in_plane` set, the two in-plane components are taken from the gradient of the same velocity potentials, with no new states, following Huang's dissertation [[18](#ref-18)]: the potential gradient above the disk, the adjoint theorem below it, and his downstream composition and blend for the in-plane components. The axial component is unchanged. The radial component is the wake's contraction.

It is meant for hover and low speed, where the wake is convected by the inflow model alone and otherwise does not contract. For the HART-II rotor in hover at C<sub>T</sub> = 0.0046 (`huang_peters`, 40 revolutions), against Landgrebe's generalized hover wake [[20](#ref-20)]:

| | Tip-vortex r/R at a wake age of 180&deg; / 360&deg; / 720&deg; | Descent z/R at 180&deg; / 360&deg; / 720&deg; | Power | Figure of merit |
|---|---|---|---|---|
| Landgrebe | 0.874 / 0.821 / 0.787 | 0.118 / 0.313 / 0.704 | | |
| `inflow_in_plane` off | 0.978 / 0.978 / 0.978 | 0.047 / 0.153 / 0.392 | 70.2 kW | 0.50 |
| `inflow_in_plane` on | 0.921 / 0.866 / 0.787 | 0.078 / 0.205 / 0.508 | 52.7 kW | 0.66 |

The wake contracts to the right radius, but more slowly than measured wakes do over the first revolution, and it still descends too slowly. The run took 19% longer.

In forward flight the in-plane components are not validated and are off in the examples. Those of the steady loads follow the linear theory at any wake skew (see [Steady and Unsteady Field](#steady-and-unsteady-field)); those of the unsteady loads are as poor as the axial one there. The table is from before the closed form of the steady field.

### Field Strength

The blade loads enter the Huang&ndash;Peters model with the factors 1/4 (steady) and 1/2 (harmonics) its pressure jump calls for, and the mean inflow is 2/&radic;3 times the first pressure term, so that it is C<sub>T</sub>/(2V<sub>T</sub>). These are the pressure integrals of Peters and He [[21](#ref-21)], who print 1/(2&pi;) and 1/&pi; because they divide the load by &rho;&Omega;<sup>2</sup>R<sup>3</sup> (&pi; times dC<sub>T</sub>) and have 2V in the equations in place of V. `inflow_thrust_scaled_loads`, the default, uses these. The old scale, with it `false`, uses 1/(2&pi;), 1/&pi; and &radic;3. Those give nearly the right mean inflow, 3/&pi; of momentum theory's (4.5% low), but a velocity field off the disk 2/&pi; of what the thrust needs (36% low); the unit tests check both against momentum theory. The [streamtube map](#streamtube-map) needs the thrust's scale and turns it on in hover even with the setting `false`. In forward flight the old scale was the default for as long as the blades trailed a single rolled-up tip vortex: that starts too far inboard and too low, and the weak field made up for it. With the [outboard sheet](#roll-up-of-the-outboard-sheet) as it leaves the blade, the wake heights are right with the field the thrust calls for. The two belong together: with one of them alone the wake of HART-II is worse.

### Streamtube Map

Below the disk the Huang&ndash;Peters wake is a cylinder of the disk's radius whose axial velocity doubles with no contraction, so a hovering rotor's wake descends too fast in too wide a tube. With `inflow_streamtube`, the default, each rotor reads its streamtube's radius R(z) from where its own tip vortices are, and the field below the disk becomes the model's azimuthal mean, carried into that tube: inside it, the profile inboard of its far-wake peak (the sheet outboard of the peak rolls up into the tip vortex) is stretched to fill the tube and scaled so that the flux through the tube, of the axial through-flow (the freestream's and the other rotors') and the induced velocity, is that through the disk; outside it, the model's field as far outside the cylinder, less the edge's half width, falling off as a dipole's beyond 1.6 R; across &plusmn;10% of the tube's radius about its edge the two blend, so a tip vortex moves at about the mean of the jet and the still air. Above the disk the mean blends back into the model's full field over 0.1 R. The in-plane components are scaled with the axial one. Each rotor's flux stays inside its own tip helix, so in a coaxial rotor each rotor has its own tube. Huang [[18](#ref-18)], Section 6.3, maps the field to a contracted wake in the same spirit, with the radius that continuity gives for the model's mean velocity at each depth; here the radius is that of the tip vortices, and continuity sets the velocity in it. The tube's radius is held between 0.5 and 1.05 R and the flux scale between 0.3 and 2, so that a disturbed wake cannot upset it. In the library the map is off until `set_streamtube_mapping(True)` on a `HuangPeters` in Python, or the same in D. C and C++ cannot change it or the two settings above.

The map needs three other things, and takes them with it: the field at the strength the thrust calls for (`inflow_thrust_scaled_loads`), without which the hovering wake is convected too slowly (Caradonna&ndash;Tung, 8&deg;: C<sub>T</sub> 0.00277 against 0.00459 measured); the in-plane components (`inflow_in_plane`), which contract the wake (without them, 0.00343, both from before the closed form of the steady loads); and in a multi-rotor, the other rotors' through-flow. Each applies with the map's weight (a setting that is on applies in full), and the map fades out in two ways:

- **With wake skew**, between 5&deg; and 15&deg;: the tube is centred on the disk's axis, and a skewed wake's axis has moved off it by about as much as the wake contracts in the first radius below it.
- **In fast axial flow**, between 2 and 5 times the mean inflow of axial through-flow. Momentum theory's slipstream contracts to (R<sub>far</sub>/R)<sup>2</sup> = (c + 1)/(c + 2) at c = through-flow/inflow, 0.87 R at c = 2 and 0.93 R at 5, so the model's own field is nearly right; and continuity makes the map's flux scale sensitive to the tube's radius, by about 25% for 1% in R at c = 10. The lower rotor of Harrington's coaxial rotor is at c &asymp; 1.2.

Past both, the model is as without the map, to the bit: HART-II BL, the H-34 and AH-1/OLS runs and the `single_prop` example are unchanged, and `prop_wing` (c &asymp; 11) differs by 0.7% in power, from the start of the run, where its inflow builds up. `"inflow_streamtube": false` gives the model without the map in hover too.

The other rotors' through-flow is the mean of their axial induced velocity over a rotor's disk. It is added to that rotor's own through-flow, which sets its mass-flow parameter and wake skew as climb would. The loads are not changed by it: the blades already see the other rotors' vortices directly. Without it, a lower rotor's wake is convected as if the upper rotor were not there, and two coincident rotors would not interfere at all.

The tube is read at the centre of each blade's [outboard sheet](#roll-up-of-the-outboard-sheet). The map has no contraction rate of its own: the tube contracts only as fast as the in-plane field moves the tip vortices inward. That field is the one of the [steady loads](#steady-and-unsteady-field), as the map's axial velocity is, and is scaled with it: what the loads change by over a revolution is left out of both. Scaled over the whole axial velocity instead, the unsteady loads' included, the wake ran away at three of the six Caradonna&ndash;Tung points below. The tip vortex moves in at the right rate up to the next blade and a little too far after it (Caradonna&ndash;Tung, 8&deg;: 0.903 / 0.847 R at 180&deg; / 360&deg;, measured 0.903 / 0.874 R), and its descent after the first blade passage is too slow (0.070 / 0.198 R below the disk, measured 0.087 / 0.273 R).

Results, default (the map) and without it (`"inflow_streamtube": false` with `inflow_in_plane` and the old scale, from before the outboard sheet), at the default inflow order:

| | measured | default | without the map |
|---|---|---|---|
| Caradonna&ndash;Tung C<sub>T</sub>, 5&deg; / 8&deg; / 12&deg;, M<sub>tip</sub> 0.44 | 0.00213 / 0.00459 / 0.00796 | 0.00200 / 0.00407 / 0.00722 | 0.00313 / 0.00578 / 0.00960 |
| Caradonna&ndash;Tung C<sub>T</sub>, 5&deg; / 8&deg; / 12&deg;, M<sub>tip</sub> 0.79 | 0.00200 / 0.00462 / 0.00792 | 0.00179 / 0.00441 / 0.00783 | 0.00344 / 0.00639 / 0.01043 |
| Harrington single, C<sub>Q</sub> error at C<sub>T</sub> 0.0005&ndash;0.0035 (8-rev wake) | | &minus;8% to &minus;1% | &minus;14% to &minus;23% |
| Harrington coaxial, C<sub>Q</sub> error at C<sub>T</sub> 0.001&ndash;0.0055 (8-rev wake) | | &minus;3% to +8% | &minus;23% to &minus;37% |
| Harrington single, with a 21-rev wake, before the closed form | | &minus;3% to +9% | |
| Harrington coaxial, with a 21-rev wake, before the closed form | | 0% to +18% | |

The longer wake adds induced power, as more of the slowly contracting helix stays near the disk: the Harrington rotor is lightly loaded and its wake slow, and it is the case most sensitive to the wake's length (Caradonna&ndash;Tung's thrust changes by about 1%). This paragraph is from before the closed form of the [steady loads](#steady-and-unsteady-field), and the rest of it from before the outboard sheet. The coaxial pair's induced torque is about 1.5 times that of two isolated rotors at half the thrust each, with either wake, against 1.4 measured by the same estimate (a fit of profile torque and induced-power factor to the single rotor's polar) and 1.07 without the map. The coupling checks out: at C<sub>T</sub> 0.004 the lower rotor's through-flow from the upper is 0.026 (the upper's whole flux crosses the lower disk; its own inflow is 0.021), and the upper's from the lower 0.014, against about 0.015 for an actuator disk 0.186 R below. The excess is the slow contraction of both wakes, as for the single rotor, compounded. Conserving the total flux, the upper rotor's through the lower rotor's tube included, took the coaxial excess from up to 26% to 15%.

### Fuselage

The flow around a fuselage crosses the rotor as upwash ahead of the hub and downwash behind it. `fuselage` in a flight condition puts one in the flow. There is none by default.

```JSON
"fuselage": {"surface": "hart_ii/fuselage.obj"}
```

| Field | Description |
|-------|-------------|
| ```surface``` | An OpenVSP model (`.vsp3`) or a Wavefront `obj` file of closed surfaces. In m, in the aircraft's axes: x aft, y to the advancing side of a counter-clockwise rotor, z up, turned by `aoa`. The name is relative to the geometry file |
| ```components``` | Optional, for an OpenVSP model. The names of the components to use. Without it, every body in the model: its fuselages, pods, stacks, ellipsoids and bodies of revolution, with their symmetric copies |
| ```origin``` | Optional, default `[0, 0, 0]`. Where the file's origin is in the aircraft's axes, m |
| ```update_angle``` | Optional, default 5. Degrees of the fastest rotor between updates of the fuselage's flow while the solution settles. In the saved revolutions it is updated at every step |

From an OpenVSP model, the panels are each component's own tessellation (`Num_U` of each section and `Num_W` around), so OpenVSP's view shows them. The bodies must be closed. Where they intersect, OpenVSP's CompGeom joins them into their outer surface, in triangles that are joined in pairs into quadrilaterals where they are nearly flat, so a fairing or a nacelle can be a component of its own. Wings, propellers and hinges are left out, since OpenCOPTER models those in other ways. Reading a model needs OpenVSP's Python module; elsewhere, an `obj` file of the same panels works:

```
	python3 oc_fly/source/vsp_surface.py model.vsp3 model.obj [--components NAME ...]
```

An `obj` file has triangles and quadrilaterals, with the corners of each counter-clockwise seen from outside.

Each panel is a source of constant strength, set so that no air crosses the surface at the panels' centers [[22](#ref-22)]. What the panels have to turn away is the freestream and the velocity of the rotors' wakes and bound vortices and of the wings, so the fuselage responds to the rotor's downwash. Its velocity acts on the blades, the wake and the wings one step later. The panels' far field is summed in groups, which keeps it within about 1% of the exact sum.

The pressure on the panels comes from the unsteady Bernoulli equation. The rotor's own part is the pressure field of the forces on the blades, and includes the pulse of each passing blade; the panels' part is the change of their potential. `-ws` writes it for ParaView (see [ParaView Output](#paraview-output)), and with it, or with `results: {fuselage_pressure_history: true}`, `results.mat` has `fuselage_c_p` (step &times; panel, over the freestream's dynamic pressure), `fuselage_force` (step &times; 3, N) and the panels' `fuselage_panel_center`, `fuselage_panel_normal` and `fuselage_panel_area`, and `fuselage_rotor_azimuth` (step &times; rotor, the azimuth of the first blade, radians, 0 downstream). From Python, `aircraft_state.set_fuselage(...)`, `fuselage_pressures()` and `fuselage_velocities()` do the same; C and C++ have matching functions.

`oc_fly/example/hart_ii/fuselage.vsp3` is an OpenVSP model of the HART-II test stand, made by `fuselage_model.py`: a smooth body of ten rounded sections, without the sting, with a round end on the boom where the stand is cut off square, and the hub fairing, a short upright cylinder with sharp edges ([[23](#ref-23)], Fig. 4). `fuselage.obj` is its 1196 panels, which the example uses. On HART-II, trimmed, with a single rolled-up tip vortex, `r_0` of 0.85 and the earlier shed-wake core of 1.5 chords, for BL / MN / MV:

| | no fuselage | fuselage | measured |
|---|---|---|---|
| Lateral cyclic &Theta;<sub>C</sub> | 1.12 / 1.07 / 1.11&deg; | 1.61 / 1.60 / 1.59&deg; | 1.92 / 2.00 / 2.00&deg; |
| Collective at 75% R | 3.44 / 3.69 / 3.35&deg; | 3.37 / 3.58 / 3.30&deg; | 3.8 / 3.9 / 3.8&deg; |
| Power | 17.5 / 19.0 / 18.6 kW | 17.0 / 18.5 / 18.2 kW | 18.3 kW (BL) |
| 1&ndash;9/rev airloads, correlation | 0.66 / 0.89 / 0.92 | 0.75 / 0.93 / 0.93 | |
| 10&ndash;50/rev airloads, predicted/measured RMS | 1.08 / 0.88 / 1.08 | 1.31 / 1.08 / 1.12 | |
| Tip vortices, RMS height error | 0.053 / 0.045 / 0.054 R | 0.053 / 0.044 / 0.053 R | |
| BVISPL mean error | +1.8 / &minus;2.2 / &minus;2.2 dB | +1.8 / &minus;1.4 / &minus;2.0 dB | |

The fuselage column is with the flapping velocity taken about the flap hinge, (r &minus; e)&beta;&#775; with e = 0.21 R, rather than r&beta;&#775;; the no-fuselage column is from before that correction. The correction moved the lateral cyclic by 0.16&ndash;0.18&deg; toward the measurement, raised the 1&ndash;9/rev correlation in BL and MN, and the MN power by 0.3 kW; the MV noise error fell from &minus;3.0 to &minus;2.0 dB.

Panels on the surface points DLR publishes for the stand give the same results within 0.01&deg;, 0.03 kW and 0.03 dB. A model without the hub fairing, with a smooth hump there instead, changed the MN noise to &minus;1.1 dB and its 10&ndash;50/rev airloads to 0.93.

The measured controls are from Table 6 of Smith et al. [[24](#ref-24)]. The fuselage's largest effect is on the lateral cyclic. The shift of 0.29&ndash;0.33&deg; agrees with the rotor simulation of van der Wall et al. [[23](#ref-23)], about 0.3&deg; at this speed (their Fig. 63c), and closes about a third of the gap to the measurement. The power does not agree: that simulation has it rise by somewhat under 1 kW (their Fig. 65), and here it falls by 0.5&ndash;0.7 kW, away from the measurement. Which of the two is right is not established.

- The flow is inviscid and stays attached: there is no wake behind the fuselage, and the mean drag of the pressures is not the fuselage's drag.
- The wake is not kept out of the fuselage. A vortex close to the surface or inside it gives wrong pressures there.
- Against the ROBIN measurements the rotor's effect on the nose and tail boom is reasonable, but the flow at and behind the pylon is not (see [ROBIN Fuselage Pressures](#robin-fuselage-pressures)).
- The inflow model does not see the fuselage.
- The pressures count a wing as in steady flow. The pressure of a change of its lift, as the wake passes it, is left out.
- In still air there is no dynamic pressure to divide by, so `fuselage_c_p` is not defined. `fuselage_pressures()` gives the pressure over the density.
- On HART-II a run takes about twice as long as without it. Updating at 1, 5 or 10&deg; changes the power by less than 2 W.
- With it the oldest part of the wake may not repeat from one revolution to the next, and the `wake` convergence test may never pass. The HART-II example runs for a fixed 15 revolutions instead, which gives the isolated rotor the same results as the `wake` test.

### HART-II Airloads and Noise

Two scripts in `oc_fly/example/hart_ii` compare oc_fly runs with DLR's HART-II measurements [[25](#ref-25)]: M<sup>2</sup>c<sub>n</sub> at 87% radius (`CnM2_<case>_ca.tec`) and the BVI noise on the microphone traverse (`<case>-contour-meas.tec`) for the BL, MN and MV cases. DLR's data may not be redistributed, so they are not in the repository: request them from DLR, install them with `hart_data.py install PATH_TO_DLR_DATA` (see `oc_fly/example/hart_ii/data/README.md`), and the scripts read them from that directory, `$HART2_DATA` or `--data DIR`. The runs to compare are oc_fly runs of `hart_ii.json5` with `hart_ii_params.json5` (all three cases), each in its own directory:

```
	python3 oc_fly/oc_fly --aero -input_geom oc_fly/example/hart_ii.json5 -input_param oc_fly/example/hart_ii_params.json5
```

Each script takes any number of `LABEL=RUN_DIR` pairs:

```
	python3 oc_fly/example/hart_ii/compare_airloads.py baseline=runs/baseline variant=runs/variant --out cmp
	python3 oc_fly/example/hart_ii/compare_acoustics.py baseline=runs/baseline variant=runs/variant --out cmp
```

`compare_airloads.py` needs `results: {spanwise_time_series: [0.87]}` in the parameters file, as in `hart_ii_params.json5`. It splits the loads, with a filter that has no phase lag, into 1&ndash;9/rev (trim and vibration) and 10&ndash;50/rev (blade-vortex interaction), and reports the error, the correlation and the BVI amplitudes and azimuth offsets on each side of the disk.

`compare_acoustics.py` reads PSU-WOPWOP's results for the deck each run writes: run `wopwop3` on the run's `cases_*.nam`, or pass `--acoustics` to oc_fly. `hart_ii_observers.json5` places the observers on the measured microphone positions, 17 &times; 13 points on a plane 2.215 m below the hub, band-passed to 6&ndash;40 BPF, so that WOPWOP's OASPL is the measured BVISPL. The plane uses the observer option `frame: "wind"`: it moves with the aircraft but stays level in the wind axes, like the tunnel traverse. The default, `frame: "body"`, also rotates the observers with the aircraft's angle of attack. oc_fly's aircraft frame is the HART-II tunnel frame (x downstream, y on the advancing side, z up), so the grids compare point for point.

In the WOPWOP deck the aircraft flies in &minus;x through a still medium, because OpenCOPTER's freestream is +x. Observers that move with the aircraft (the HART-II plane, or spheres around the rotor) do not depend on this; fixed ground observers for a flyover must be placed with the aircraft travelling in &minus;x.

The tip-vortex core radius `r_0` is 0.2 average chord, as in the other examples, and was not chosen on these cases: with 0.1 the RMS error of the noise is the same in BL (2.5 dB) and 0.1 dB lower in MV. The measured cores are about 0.05&ndash;0.12 chord. With a single rolled-up tip vortex and the velocity taken at the quarter chord alone, `r_0` had to be fitted, to 0.65, because the core then stood in for both the unfinished roll-up and the chord.

The example flies each blade's own measured motion (`motion_fit.py` fits it to DLR's data). The test's blade 1, on which the airloads and the tip-vortex positions were measured, flew 6 mm higher at the tip than the four-blade average and with about 0.5&deg; less nose-down twist, while the thrust and the trim are of all four blades. oc_fly records the loads of its blade 2, which flies as blade 1. The shaft angle is DLR's effective 4.5&deg; in all three cases.

The blades are turbulent from 5% chord (`xtr: 0.05`). Where their boundary layer turned turbulent in the test is not known to us; this gives the drag of the airfoil table DLR supplied for the rotor (`NACA23012.C81`), and was chosen for that, not for the power.

The results for BL / MN / MV (15 revolutions), and those of the single tip vortex with its fitted core, the old inflow scale and natural transition at `n_crit` 4:

| | Predicted | Single tip vortex, `r_0` 0.65 | Measured |
|---|---|---|---|
| Collective (&deg;) | 3.39 / 3.61 / 3.41 | 3.55 / 3.80 / 3.60 | 3.8 / 3.9 / 3.8 |
| Lateral cyclic (&deg;) | 1.62 / 1.57 / 1.62 | 1.82 / 1.81 / 1.81 | 1.92 / 2.00 / 2.00 |
| Power (kW) | 19.6 / 20.6 / 20.3 | 16.5 / 18.0 / 17.6 | 18.3 / &ndash; / &ndash; |
| Mean M<sup>2</sup>c<sub>n</sub> at 0.87R | 0.097 / 0.096 / 0.096 | 0.097 / 0.098 / 0.097 | 0.090 / 0.101 / 0.103 |
| 1&ndash;9/rev airloads, RMS error (measured RMS) | 0.0109 / 0.0171 / 0.0113 | 0.0190 / 0.0218 / 0.0160 | (0.0162 / 0.0429 / 0.0450) |
| 1&ndash;9/rev airloads, correlation | 0.87 / 0.95 / 0.97 | 0.75 / 0.94 / 0.94 | |
| 10&ndash;50/rev airloads, predicted/measured RMS | 1.00 / 1.11 / 1.11 | 1.72 / 1.27 / 1.47 | |
| 10&ndash;50/rev airloads, correlation | 0.52 / 0.54 / 0.30 | 0.21 / 0.46 / 0.36 | |
| BVI azimuth lag, advancing side (&deg;) | +14.1 / +9.5 / +3.9 | +9.7 / &minus;0.7 / +2.1 | |
| BVI azimuth lag, retreating side (&deg;) | +1.2 / +1.1 / +1.1 | +2.5 / +1.8 / +1.4 | |
| Tip-vortex height, RMS error (R), see below | 0.027 / 0.030 / 0.055 | 0.059 / 0.045 / 0.063 | |
| BVISPL over the plane, mean error (dB) | &minus;0.9 / &minus;2.6 / &minus;3.3 | +2.6 / +0.2 / +0.7 | |
| BVISPL over the plane, RMS error (dB) | 2.8 / 4.2 / 5.2 | 5.2 / 3.0 / 3.5 | |
| Highest BVISPL, advancing side (dB) | 109.7 / 107.2 / 110.2 | 113.3 / 113.0 / 115.2 | 113.5 / 112.4 / 117.0 |
| Highest BVISPL, retreating side (dB) | 109.7 / 108.6 / 108.9 | 109.8 / 109.5 / 110.7 | 111.5 / 111.1 / 111.7 |

The low-frequency airloads, the size of the BVI airloads and BL's noise are better, with nothing fitted.

In the predicted column the blades start at their root cutout, 0.22 R. Until then the example had them 0.0075 R further in, and the tips with them, in the single-vortex column and in all the comparisons below too. Moving them out took the collective down by 0.1&deg;, the power up by 0.04 / 0.05 / 0.11 kW, the mean noise error from &minus;0.1 / &minus;3.1 / &minus;2.5 to &minus;0.7 / &minus;2.4 / &minus;3.1 dB and MV's advancing BVI lag from 13.5 to 3.9&deg;. Turning the lift by the wind over the [bound vorticity](#vortices-close-to-a-blade), instead of by the one that sets the circulation, then added 0.25 / 0.19 / 0.20 kW and took 0.1&ndash;0.2 dB off the mean noise; the airloads stayed the same.

The predicted column is also with the [exact field of the steady loads](#steady-and-unsteady-field). With the series for all of the loads, and lift loading the mass sources, the 1&ndash;9/rev airloads were 10&ndash;12% worse (0.0121 / 0.0187 / 0.0127), but MN and MV were closer to the test in noise (RMS error 2.6 / 3.0 / 4.0 dB) and in the height of the vortices (0.023 / 0.022 / 0.034 R; in both cases at the measured points of the PIV planes, from the height at which the vortices cross them; the single-vortex column was computed another way). The heights are worst on the advancing side. Taking lift off the mass sources alone, with the series, gives 2.6 / 5.1 / 4.3 dB, so MN's earlier agreement rested on an error. A straight, rigid wake is what the linear theory assumes; what the real wake does instead on the advancing side is not yet known. What is not right:

- **The advancing side is too quiet**: its highest level is 3.8, 5.2 and 6.8 dB low in BL, MN and MV, where the fitted core was closer (0.2 low, 0.6 high and 1.8 low). MV's advancing BVI airloads are 0.53 of the measured, peak to peak.
- **BVI timing on the advancing side** is 14&deg; late in BL, 9&deg; in MN and 4&deg; in MV, and the correlation of the 10&ndash;50/rev airloads is still low. The wake's height is not the cause in BL, by a test made before the steady field was exact: with each blade meeting the trailed vortices at heights fitted to the PIV, as a diagnostic, BL's lag and noise error stay (13.7&deg;, 2.8 dB RMS). In MV the lag, 13.5&deg; then, falls to 4.9&deg;, but the advancing side is no louder and the noise error grows from 4.0 to 4.6 dB. The fit takes the height error from 0.028 to 0.017 R in BL and from 0.025 to 0.005 R in MV.
- **The power is 7% high in BL** (19.6 kW against 18.3), and depends on the transition more than on anything else. By the energy balance, for BL in kW (from before the steady field was exact and the lift's direction was that of the wind over the bound vorticity, which add 0.1 and 0.25 kW):

  | Blade drag | Profile | Induced | Taken from the wind | Total | Mean c<sub>d</sub> |
  |---|---|---|---|---|---|
  | Tripped at 5% chord (the example) | 16.9 | 10.3 | &minus;8.0 | 19.2 | 0.0108 |
  | DLR's table | 16.8 | 10.4 | &minus;8.0 | 19.2 | 0.0107 |
  | Natural transition, `n_crit` 4 | 12.6 | 10.6 | &minus;8.2 | 15.0 | 0.0080 |
  | Natural transition, `n_crit` 9 | 10.4 | 10.9 | &minus;8.3 | 13.1 | 0.0067 |

  The induced power, which is what is left after the other two, is only 1.04 times momentum theory's minimum without the fuselage (at `n_crit` 4), where 1.1&ndash;1.2 is usual, so it may be 1&ndash;2 kW low. A degree of shaft angle is worth 2 kW, and DLR gives the tunnel's correction as 0.8 to 1.1&deg;.
- **Lead-lag is left out**, and does not explain the timing. The measured blades trail the hub's azimuth by about 1.15&deg;, with &plusmn;0.25&deg; at 1/rev. Flying that as well (with natural transition) leaves the power within 0.02 kW, the noise RMS error within 0.1 dB and the wake heights within 0.002 R, and makes the BVI 0.7&ndash;1.1&deg; later still (the blades' lead-lag velocity, about 0.5% of the tip speed, was not included).
- **BL's noise depends on details.** Convecting the sheet's filaments together at their centre, instead of each on its own, changes it by 4 dB, so part of its improvement may be luck.

Two older changes also moved these results, with the single tip vortex. Until the shed-wake core was reduced from 1.5 to 0.25 chord, `r_0` was 0.85, with airloads ratios of 1.31 / 1.08 / 1.12 and mean noise errors of +1.8 / &minus;1.4 / &minus;2.0 dB. The larger shed core left out most of the unsteady lag, and the larger vortex core made up for it.

The prescribed flapping was also wrong in two ways: the mean and even harmonics of the measured deflection were applied upside down, which put the blade tips 0.012 R too high in BL, and the flapping velocity was too small by a factor of &Omega; (oc_fly passed it per radian, the solver takes rad/s). Without the fuselage, correcting them took the airloads ratio at `r_0` 0.85 (and the earlier shed-wake core) from 1.15 / 0.94 / 1.13 to 1.08 / 0.89 / 1.08, the BVISPL mean error from +1.9 / &minus;3.1 / &minus;0.6 dB to +1.8 / &minus;2.1 / &minus;2.2 dB, and the correlation of the 1&ndash;9/rev airloads from 0.70 / 0.91 / 0.77 to 0.66 / 0.89 / 0.92.

No HART-II run outside the three is included.

### Caradonna&ndash;Tung Rotor in Hover

`oc_fly/example/caradonna_tung` holds the two-bladed model rotor of Caradonna and Tung [[26](#ref-26)] in hover: untwisted, untapered NACA 0012 blades of aspect ratio 6, rigid, at collectives of 2&deg; to 12&deg; and tip Mach numbers of 0.23 to 0.89. The data are the section lift at five radii (`section_lift.csv`), the thrust coefficient where the report gives it, and the tip-vortex radius and descent against wake age at 5&deg;, 8&deg; and 12&deg; (`wake_geometry.csv`, digitized). Torque was not measured, so this case checks thrust, loading and wake geometry, but not power or figure of merit.

`caradonna_tung.py` runs the measured collective, rotor speed and tip Mach number, with no trim, and compares:

```
	python3 oc_fly/example/caradonna_tung/caradonna_tung.py run runs/ct
	python3 oc_fly/example/caradonna_tung/caradonna_tung.py run runs/ct --no-streamtube
	python3 oc_fly/example/caradonna_tung/caradonna_tung.py run runs/ct --no-contraction
	python3 oc_fly/example/caradonna_tung/caradonna_tung.py compare runs/ct --plots cmp
```

The default run is oc_fly's default, the [streamtube map](#streamtube-map) with the thrust-scaled field and in-plane convection. `--no-streamtube` turns the map off and keeps `inflow_in_plane` (see [In-Plane Inflow](#in-plane-inflow)), and `--no-contraction` turns both off; `compare` shows those it finds. The default cases are 5&deg;, 8&deg; and 12&deg; at tip Mach numbers of about 0.44 and 0.79; `list` names the rest, and `--dry-run` writes the input files only. The inflow order is oc_fly's, (2,1) for two blades (`--order`; see [Inflow Order](#inflow-order)).

The report prints most of its section lift rows in a different order from their column headings (0.96 R comes third). `section_lift.csv` has them at their true stations; its header gives the evidence and the digits that are unclear in the scan. The root cutout is not given, and 0.2 R is scaled from a sketch.

The tip-vortex core `r_0` is 0.2 chord, as in the other examples.

Results, as C<sub>T</sub> (40 revolutions, 8 revolutions of wake) for the three kinds of run, and the tip vortex's r/R and descent z/R at wake ages of 180&deg; and 360&deg; for the default (the outermost filament of the sheet) and `--no-streamtube`. The `--no-streamtube` and `--no-contraction` columns are from before the outboard sheet, with a single rolled-up tip vortex and `r_0` 0.3, and from before the in-plane velocity of the unsteady loads was right in optimized builds (`--no-streamtube` at 8&deg; and Mach 0.44 now gives 0.00601):

| Case | M<sub>tip</sub> | C<sub>T</sub>, measured | default | `--no-streamtube` | `--no-contraction` | r/R, measured | r/R, default; no streamtube | z/R, measured | z/R, default; no streamtube |
|---|---|---|---|---|---|---|---|---|---|
| 5&deg; | 0.433 | 0.00213 | 0.00200 | 0.00313 | 0.00291 | 0.917 / 0.877 | 0.916 / 0.875; 0.928 / 0.886 | 0.050 / 0.195 | 0.050 / 0.126; 0.118 / 0.254 |
| 8&deg; | 0.439 | 0.00459 | 0.00407 | 0.00578 | 0.00541 | 0.903 / 0.874 | 0.903 / 0.847; 0.910 / 0.853 | 0.087 / 0.273 | 0.070 / 0.198; 0.166 / 0.350 |
| 12&deg; | 0.433 | 0.00796 | 0.00722 | 0.00960 | 0.00906 | 0.877 / 0.848 | 0.879 / 0.828; 0.895 / 0.821 | 0.112 / 0.393 | 0.115 / 0.279; 0.222 / 0.458 |
| 5&deg; | 0.794 | 0.00200 | 0.00179 | 0.00344 | 0.00319 | 0.917 / 0.877 | 0.922 / 0.884; 0.925 / 0.881 | 0.050 / 0.195 | 0.049 / 0.116; 0.127 / 0.270 |
| 8&deg; | 0.794 | 0.00462 | 0.00441 | 0.00639 | 0.00597 | 0.903 / 0.874 | 0.895 / 0.847; 0.907 / 0.848 | 0.087 / 0.273 | 0.076 / 0.219; 0.179 / 0.373 |
| 12&deg; | 0.794 | 0.00792 | 0.00783 | 0.01043 | 0.00991 | 0.877 / 0.848 | 0.877 / 0.821; 0.894 / 0.817 | 0.112 / 0.393 | 0.118 / 0.294; 0.238 / 0.483 |

With the default the thrust is low at every point: by 6%, 11% and 9% at Mach 0.44 and by 10%, 5% and 1% at Mach 0.79. All six settle, with no change left from one revolution to the next. At 5&deg; and Mach 0.79 the report's C<sub>T</sub> of 0.00200 is 5% below the 0.00211 its own section lift integrates to over the five stations; the other five agree with their printed values within 1%.

The section lift is about right outboard and too low inboard (8&deg;, Mach 0.44: 0.175 / 0.266 / 0.258 at 0.50 / 0.80 / 0.96 R, against 0.234 / 0.289 / 0.268), most of all at 5&deg; (0.073 and 0.042 at 0.50 R, against 0.103). At 12&deg; and Mach 0.79 it is 6% and 11% high at 0.8 and 0.89 R, where the sections are near Mach 0.7, so the agreement in thrust there is between errors of opposite sign. The tip vortex is within 0.01 R of the measured radius and 0.02 R of the measured height when the next blade passes, at 180&deg;, and from there it descends too slowly: at 360&deg; it is 0.05&ndash;0.11 R too high, and up to 0.03 R too far in.

Before the in-plane velocity was put right (see [Streamtube Map](#streamtube-map)) the thrust was &minus;1%, &minus;5% and +2% at Mach 0.44 and &minus;5%, +4% and +17% at Mach 0.79. An error in optimized builds had left out most of what the unsteady loads add to it, so the better agreement at Mach 0.44 was not the model's.

With the series for the [steady loads](#steady-and-unsteady-field) in place of the closed form the thrust was +6%, &minus;4% and &minus;2% at Mach 0.44 and +22%, +5% and +7% at Mach 0.79, with too little lift at the tip, and the vortex 0.02&ndash;0.05 R too low and too wide at 180&deg;.

Without the map the wake is convected in the Huang&ndash;Peters cylinder, where the tip vortices descend at nearly the speed of the jet inside them; the thrust is 21&ndash;72% high, the excess inboard (8&deg;, Mach 0.44: 0.358 at 0.50 R against 0.234). Without contraction too it is 14&ndash;59% high, with the vortices at 0.97 R. The section lift barely depends on the number of inboard trailers (2 to 16), their core, the near-wake angle (20&deg; to 90&deg;) or the airfoil model (C81 or NeuralFoil): each changed the thrust at 8&deg; by 2% or less in earlier runs with the map and the (6,4) order.

### H-34 at High Advance Ratio

`oc_fly/example/h34` holds the full-scale H-34 rotor tests of McCloud et al. [[27](#ref-27)] at advance ratios from 0.46 to 1.05. The data are as reduced by Harris [[9](#ref-9)], Appendix 11.6. The rotor's cyclic was set to zero the once-per-revolution flapping at a fixed collective and shaft angle. `h34_code_comparison.csv` has the CAMRAD II, CHARM and RCAS results for the same points from the same report (Appendices 11.10&ndash;11.12). All three codes used the standard NACA 0012 C81 deck of Appendix 11.9, which is `oc_fly/example/polars/NACA0012_standard.C81`.

`h34_trim.py` trims oc_fly the way the test was. It holds the measured collective and shaft angle and prescribes the flapping (coning only), with the coning from the mean flap-hinge moment balance. It then drives the once-per-revolution aerodynamic hinge moment to zero with the cyclic, taking the hub loads from the blade-load history:

```
	python3 oc_fly/example/h34/h34_trim.py run runs/h34 subset --jobs 6
	python3 oc_fly/example/h34/h34_trim.py compare runs/h34
```

`subset` is one point per advance-ratio block and shaft angle (27 points), `all` the 149 points below retreating-blade stall with a known tip Mach number, or name points from `list`. The free wake is convected by the Huang&ndash;Peters field (`--inflow`; past a 90&deg; wake skew, at the aft shaft angles where the net flow is up through the disk, it uses the mirrored skew). At these advance ratios the convection matters little: with `--inflow null_inflow`, which convects the wake with the freestream alone, the trimmed C<sub>T</sub>/&sigma; changes by at most 0.003 (under 0.0012 at all but two points), and the cyclic by at most 0.25&deg; at all but one point (0.9&deg;). The free wake leaves the hinge moments scattered from one revolution to the next by about 0.3&deg; of flapping, which sets the trim tolerance and moves the cyclic by about 0.1&deg;.

The example includes three things the tables and a rigid blade leave out. Each is a separate option, and each was checked against the test:

- **Spanwise skin friction** (`yawed_flow: "friction"`, see [Yawed Flow](#yawed-flow)). At &psi; = 0&deg; and 180&deg; the blade lies along the freestream, and the friction of the spanwise flow points aft, straight into the H-force.
- **The blade shank** (`root_drag`, see [Root End Drag](#root-end-drag)), with c<sub>d</sub> 0.04, about five times the airfoil's c<sub>d0</sub> as Harris quotes.
- **Elastic twist**, prescribed (`elastic_twist`; `--no-elastic-twist` leaves it out). The H-34 blades had their trailing edge bent up over 0.8&ndash;0.9 R, a trim tab that CAMRAD II modelled as c<sub>m</sub> = +0.03 there; with the real torsional stiffness the blade twists nose up by about 1&deg; at the tip, more on the advancing side (Harris, &sect;7.1). `h34_trim.py` prescribes CAMRAD II's computed tip twist (Harris, Fig. 7-8), linear along the span and interpolated in advance ratio. It was computed at zero collective and shaft angle; the tab moment depends on the dynamic pressure, not the collective, so it is used at every point. It is another code's result, not a measurement.

Over the 27-point subset (`near_wake`, Huang&ndash;Peters convection), mean values, and the RMS of prediction &minus; measurement as a fraction of the RMS measured value:

| | Measured | oc_fly, rigid, no friction or shank | oc_fly, friction + shank | oc_fly, friction + shank + elastic twist | CAMRAD II | CHARM | RCAS |
|---|---|---|---|---|---|---|---|
| C<sub>T</sub>/&sigma; | 0.0314 | 0.0330 (17%) | 0.0330 (17%) | 0.0334 (14%) | 0.0299 (8%) | 0.0365 (29%) | 0.0341 (13%) |
| C<sub>Q</sub>/&sigma; | 0.00108 | 0.00059 (51%) | 0.00079 (42%) | 0.00086 (43%) | 0.00040 (84%) | 0.00152 (61%) | &minus;0.00003 (113%) |
| C<sub>H</sub>/&sigma; | 0.00451 | 0.00148 (66%) | 0.00310 (33%) | 0.00316 (31%) | 0.00561 (45%) | 0.01085 (173%) | 0.00482 (15%) |
| B<sub>1s</sub> | 7.60&deg; | 5.79&deg; (24%) | 5.79&deg; (24%) | 6.78&deg; (11%) | 7.04&deg; (8%) | 7.28&deg; (8%) | 6.88&deg; (11%) |
| A<sub>1s</sub> | &minus;2.64&deg; | &minus;1.04&deg; (65%) | &minus;1.03&deg; (65%) | &minus;1.16&deg; (61%) | &minus;1.30&deg; (51%) | &minus;1.82&deg; (43%) | &minus;1.57&deg; (41%) |

The column with elastic twist is current; the other two oc_fly columns are from before the pitch-rate term, the smaller shed-wake core and the [outboard sheet](#roll-up-of-the-outboard-sheet), each of which moved the current one by little (the last by 0.0003 in C<sub>T</sub>/&sigma; and 0.03&deg; in cyclic), and from before the lift's direction and the false solutions were corrected, which lowered its C<sub>Q</sub>/&sigma; from 0.00102 to 0.00086. The exact field of the [steady loads](#steady-and-unsteady-field) changed nothing here but the lateral cyclic, by 0.08&deg;. The trim used to stop once the cyclic hinge moments balanced, with the coning up to 0.9&deg; from its own balance; now it balances all three, which is most of the change in the mean lateral cyclic from &minus;0.91&deg; to &minus;1.16&deg;; the other quantities hardly moved. The other two oc_fly columns have the old trim. All are from before the lift was turned by the wind over the [bound vorticity](#vortices-close-to-a-blade), which changes the two points that were repeated by less than 0.0001 in C<sub>T</sub>/&sigma; and by 0.03&deg; in cyclic.`compare` prints the same per advance-ratio block. Thrust tracks the test closely. It is about 6% low at &mu; = 0.46 and 38% high at &mu; = 1.05. Friction and the shank double the H-force and raise the torque, without moving thrust or cyclic. The prescribed twist halves the longitudinal cyclic error, as Harris found with CAMRAD II, and raises the torque further. The H-force is still a third low at every advance ratio, and the lateral cyclic, which no code matched, is still 1.5&deg; off. The hub loads include the coning: the blade loads are resolved in the coned blade's frame and turned into the shaft frame; at these thrusts the coning is under 4.4&deg; and changes C<sub>H</sub>/&sigma; by about 0.00006.

With the removed `legacy` circulation model (tag `last-legacy-circulation`) the thrust was 0.013 high on average and the H-force had the wrong sign. At a fixed collective its near-wake doubling (section angles about twice the geometric angle inboard) was not absorbed by a thrust trim, as it was on HART-II.


### AH-1/OLS Blade-Vortex Interaction Noise

`oc_fly/example/ols` holds run 3017 of the 1/7-scale AH-1/OLS model rotor test in the DNW (1982; report DFVLR IB 129-83/13, and Boxwell et al. [[28](#ref-28)]): a two-bladed teetering rotor with stiff blades, at &mu; = 0.164, C<sub>T</sub> = 0.0054, M<sub>H</sub> = 0.664 and the tip-path plane 1&deg; aft, a descent condition with strong blade-vortex interaction. Its blades are close to rigid, which makes it a rigid-blade acoustics case. The data are the in-flow microphone time histories (`ols_3017_microphones.csv`, digitized from the report's plots, so the sharpest spikes are undersampled) and the blade surface pressures at 96% radius and 3% chord (`ols_3017_le_pressure.csv`). The test's performance was not published; this is the one point with published controls.

`ols_trim.py` prescribes the measured flapping, trims the collective and cyclic to the measured thrust and zero once-per-revolution teeter moment, reruns the trimmed point with PSU-WOPWOP (`wopwop3` on the PATH), and compares:

```
	python3 oc_fly/example/ols/ols_trim.py run runs/ols
	python3 oc_fly/example/ols/ols_trim.py compare runs/ols --plots cmp
```

The microphone records have no time origin relative to the blade azimuth, so the comparison fits one time shift common to all microphones. The pressures do: sample 0 is &psi; = 0. The predicted pressure is the section lift spread over the chord as a flat plate's. The section is the standard NACA 0012 C81 deck in place of the OLS/TAAT section, for which there are no public tables.

Current results (C81, `near_wake`, Huang&ndash;Peters (2,1), `r_0` 0.2, as in the other examples):

| | measured | oc_fly |
|---|---|---|
| &theta;<sub>75</sub> | 6.14&deg; | 6.36&deg; |
| &theta;<sub>1c</sub> | 0.9&deg; | 1.54&deg; |
| &theta;<sub>1s</sub> | &minus;1.39&deg; | &minus;1.89&deg; |
| &Delta;p at 0.96 R, 3% c: mean / 1/rev amplitude / 10&ndash;60/rev RMS | 43.8 / 17.8 / 2.9 kPa | 23.6 / 5.9 / 1.8 kPa |

| Mic | Position | Peak-to-peak, measured / oc_fly | BVISPL (6&ndash;40 BPF), measured / oc_fly | Correlation |
|---|---|---|---|---|
| 2 | upstream, in plane | 61.6 / 31.2 Pa | 106.7 / 101.4 dB | 0.88 |
| 3 | upstream, 30&deg; down | 63.2 / 57.5 Pa | 107.5 / 106.2 dB | 0.74 |
| 4 | upstream, 45&deg; down | 48.1 / 53.4 Pa | 107.0 / 106.2 dB | 0.35 |
| 6 | advancing side, in plane | 56.0 / 32.2 Pa | 106.7 / 102.1 dB | 0.91 |
| 7 | advancing side, 30&deg; down | 33.0 / 48.8 Pa | 103.8 / 104.3 dB | 0.55 |
| 8 | retreating side, in plane | 40.5 / 21.5 Pa | 102.8 / 97.5 dB | 0.84 |
| 9 | retreating side, 30&deg; down | 42.1 / 39.1 Pa | 104.7 / 104.4 dB | 0.71 |
| 10 | retreating side, 45&deg; down | 48.1 / 41.4 Pa | 105.7 / 105.2 dB | 0.30 |

The in-plane thickness pulses line up in shape and time, but are 4&ndash;6 dB low whatever the core. The BVI pulses below the rotor have the measured sign and timing to within a few degrees; at mics 4 and 10 they arrive early, so their correlation is low. Thrust needs 0.22&deg; more collective than measured and the cyclics are 0.5&ndash;0.6&deg; off. The leading-edge pressure has the measured shape (correlation 0.83) but 0.64 of the size of its BVI events (1.85 against 2.88 kPa at 10&ndash;60/rev; 2.75 before the [steady field](#steady-and-unsteady-field) was exact) and half the mean level, at a station within half a chord of the tip.

Over the five microphones below the rotor (3, 4, 7, 9, 10) the BVISPL error is &minus;0.5 dB on average and 0.8 dB RMS, the largest microphone 3's &minus;1.3 dB. With the lift turned by the wind that sets the circulation, instead of the one over the [bound vorticity](#vortices-close-to-a-blade), it was +0.3 and 0.6 dB. With the series for all of the loads it was +0.2 and 1.4 dB. With a single rolled-up tip vortex it was &minus;0.2 and 1.9 dB with the core that fits this case, 0.5 chord, and the leading-edge pressure had half the measured BVI content (1.5 kPa). `ols_trim.py run --core` sets the core. The section data are the generic NACA 0012 deck, and the digitized records undersample the sharpest spikes, so the measured levels are if anything low.

### Harrington Rotor 1 in Hover

`oc_fly/example/harrington` holds Harrington's rotor 1 [[29](#ref-29)] in hover, both alone and as a coaxial pair: two blades, R = 3.81 m, tapered and untwisted, thickness from 30% at the root to 13% at the tip, tip speed 152 m/s, rotors 0.19R apart. The report gives the polar of thrust against torque, not pitch, so `harrington.py` trims each point to its C<sub>T</sub> and compares the torque and the figure of merit with the polar digitized in `harrington_rotor1.csv`. Each coaxial rotor is trimmed to half the thrust; the test balanced their torques.

```
	python3 oc_fly/example/harrington/harrington.py run OUT [--config single coaxial] [--xtr X] [--inflow default|no_streamtube|thrust_scaled] [--order MO ME] [--wake-trail 4]
	python3 oc_fly/example/harrington/harrington.py compare OUT --plot harrington.png
```

The blades were wooden, with plywood skin over the spar aft of 22.6% chord, and the measured zero-thrust torque gives a mean profile drag coefficient of 0.0115, that of mostly turbulent sections. The sections are therefore tripped at the seam, `xtr: 0.226` (with n<sub>crit</sub> = 4 ahead of it). C<sub>Q</sub> error against the measured polar (coefficients on one disk, 24 revolutions, 8 of wake, oc_fly's default inflow: the [streamtube map](#streamtube-map) and order (2,1)):

| single C<sub>T</sub> | C<sub>Q</sub> error | FM, oc_fly / measured | | coaxial C<sub>T</sub> | C<sub>Q</sub> error | FM, oc_fly / measured |
|---|---|---|---|---|---|---|
| 0.0005 | &minus;8% | 0.19 / 0.17 | | 0.001 | &minus;3% | 0.22 / 0.22 |
| 0.0015 | &minus;1% | 0.49 / 0.48 | | 0.002 | +8% | 0.40 / 0.43 |
| 0.0025 | &minus;2% | 0.60 / 0.59 | | 0.004 | +7% | 0.57 / 0.61 |
| 0.0035 | &minus;6% | 0.64 / 0.61 | | 0.0055 | +1% | 0.63 / 0.64 |

At the coaxial rotor's lowest thrust the wake is so slow that the trim takes about 45 revolutions to settle: that point is from a run of 60 (`--revs 60`). After 24 its thrust still swings about the target.

With the series for the [steady loads](#steady-and-unsteady-field) in place of the closed form the errors were &minus;8% to +4% single and &minus;4% to +13% coaxial. What remains:

- **Profile power, about 13% low.** At the lowest thrust the torque is nearly all profile drag. With free transition (n<sub>crit</sub> = 4, no trip) it is 27% low, as the thick inboard sections keep laminar flow over much of the chord; tripping at the seam recovers half of that. What remains is NeuralFoil's drag of these 13&ndash;30% sections, or a rougher surface than a trip at the seam represents.
- **Induced power.** With the profile power 13% low, the single rotor's induced power is about right at low thrust and a few percent low at the highest; the coaxial rotor's is too high except at the highest thrust. In both it falls against the test as the thrust rises. The wake's contraction and descent are not right yet either (see [Streamtube Map](#streamtube-map)).

These are from before the closed form, and have not been repeated: with a 21-revolution wake the single rotor's error was &minus;3% to +9% and the coaxial's 0% to +18%; and without the other rotors' through-flow the coaxial torque was +1% at C<sub>T</sub> 0.002 and +5% at 0.004, against +8% and +13% with it. It stays in the model, because without it each wake is convected as if the other rotor were not there.

Without the map (`--inflow no_streamtube`, from before the outboard sheet) the torque is 14&ndash;23% low single and 23&ndash;37% low coaxial, the coaxial rotors barely interact, and the coaxial figure of merit exceeds 1 above C<sub>T</sub> = 0.005: the Huang&ndash;Peters field moves the wake down at about the full jet speed in a tube that does not contract, so the helix is too sparse and induces too little. `--inflow thrust_scaled` (`inflow_thrust_scaled_loads` without the map) makes that worse, since the stronger field convects the wake away faster.

### ROBIN Fuselage Pressures

`oc_fly/example/robin` holds the ROBIN (Rotor Body Interaction) fuselage of the NASA Langley tests with a four-bladed rotor in forward flight, at &mu; = 0.151 and 0.231, C<sub>T</sub>/&sigma; = 0.040, 0.066 and 0.082, shaft 3&deg; forward [[30](#ref-30)]. The data are from the report's tables, as C<sub>p,mod</sub> = (p &minus; p<sub>&infin;</sub>)/(&rho;V<sub>tip</sub><sup>2</sup>) &times; 100, the report's form: `robin_steady_pressures.csv` has the mean pressures at 52 orifices around the body at four stations (also for the report's two lower advance ratios), and `robin_unsteady_pressures.csv` the pressures over a revolution at 20 orifices, along the top centreline and around the body and pylon at x/l 0.895. The headers of the files note three places where the report's tables are at odds with themselves.

`robin_body.py` writes the body and its pylon as panels (`robin_body.obj`) from the analytic super-ellipse definition, with the corrected coefficients of Hillier et al. [[31](#ref-31)] and the report's pylon, the body yawed 1.2&deg; and set at the hub position of the test. The rotor has rigid blades (NACA 0012, &minus;8&deg; twist, root cutout 0.24R, NeuralFoil) trimmed to the thrust and zero hub moments; the test trimmed its articulated rotor to zero first-harmonic flapping.

```
	python3 oc_fly/oc_fly --aero -input_geom oc_fly/example/robin/robin.json5
	python3 oc_fly/oc_fly --aero -input_geom oc_fly/example/robin/robin.json5 -input_param oc_fly/example/robin/robin_thrust_params.json5
	python3 oc_fly/example/robin/robin_compare.py RUN_DIR [RUN_DIR ...] --plot robin.png --plot-pulses pulses.png
```

`robin_params.json5` has the middle thrust at both speeds, `robin_thrust_params.json5` the low and high ones; each run takes its own directory, and `robin_compare.py` reads what it finds in those it is given. Current results at the middle thrust (24 revolutions):

| | &mu; = 0.151, measured / oc_fly | &mu; = 0.231, measured / oc_fly |
|---|---|---|
| &theta;<sub>75</sub> | 10.3 / 6.8&deg; | 10.4 / 6.9&deg; |
| &theta;<sub>1c</sub> | &minus;2.7 / &minus;1.8&deg; | &minus;0.4 / &minus;1.6&deg; |
| &theta;<sub>1s</sub> | 2.4 / 2.3&deg; | 3.8 / 3.5&deg; |
| Top centreline, RMS error in C<sub>p,mod</sub> &times; 100 | 0.22 | 0.48 |
| the same without x/l = 1.001 | 0.12 | 0.29 |

The longitudinal cyclic is within 0.3&deg; of the test and the lateral 0.9&deg; and 1.2&deg; off, in opposite directions; the collective is 3.5&deg; low, against 0.2&ndash;0.3&deg; on HART-II. Smith et al. [[32](#ref-32)] found the same of this test: a Navier-Stokes and a vorticity-transport code both needed 4&ndash;5&deg; less collective than reported. That points to the reported angle rather than to the rotor model here. At &mu; = 0.151 the pressures fall within the range measured over a revolution along most of the body: the nose, the pylon and the tail boom. Two places differ, both at the ends of the pylon, where the inviscid, attached panel flow (see [Fuselage](#fuselage)) meets corners the real flow does not follow. The pylon starts bluntly at x/l = 0.4, and the flow stagnates there and then overshoots in suction over its shoulder: at x/l = 0.467 oc_fly gives &minus;0.71 against &minus;0.04 at &mu; = 0.231. At the pylon's aft end, x/l &asymp; 1.0, its closure meets the body in a concave corner, which the panel flow turns into a stagnation point (+0.45 and +0.70 against a measured suction of &minus;0.18 and &minus;0.61); the real flow leaves the pylon there. The nose stagnation pressure is also about 1.5 times the measured value at both speeds.

**Rotor effect on the mean pressures.** The change of the ring pressures from the low to the high thrust takes out the body's own flow. Averaged around each ring (C<sub>p,mod</sub> &times; 100):

| x/l | &mu; = 0.151, measured / oc_fly | correlation around the ring | &mu; = 0.231, measured / oc_fly | correlation around the ring |
|---|---|---|---|---|
| 0.35, nose | 0.077 / 0.088 | 0.84 | 0.088 / 0.101 | 0.92 |
| 1.17, behind the pylon | 0.084 / 0.095 | &minus;0.16 | 0.092 / 0.105 | &minus;0.30 |
| 1.35, tail boom | 0.072 / 0.050 | &minus;0.10 | 0.090 / 0.072 | 0.04 |
| 1.54, tail boom | 0.016 / &minus;0.048 | 0.65 | 0.025 / 0.000 | 0.69 |

The average over the body is right at &mu; = 0.231 (0.080 / 0.080) and a little low at 0.151 (0.069 / 0.061), where it falls too steeply along the tail boom: at the last station the pressure drops by 0.05 with thrust, against a measured rise of 0.02. How the change is distributed around the body is only right at the nose and at the last station. The mean pressures themselves are good at the nose (correlation 0.97 and above around the ring at every condition) and poor behind the pylon: at x/l 1.17 and 1.35 they are 0.13&ndash;0.33 too high on average, with a correlation of 0.64 at best and negative in places. The panel flow stays attached behind the pylon, and the test's hub and support strut are not modelled.

**Vortices on the tail boom.** This example has a vortex core `r_0` of 0.85 chord, not the 0.2 of the others. At &mu; = 0.151 the rotor's vortices run into the tail boom. A real one is cut or wraps around the body; here it passes through the panels, which then get the suction of its core. At the high thrust, with a core of 0.2, the mean at x/l 1.54 is &minus;0.25 against &minus;0.01 measured; with 0.85 it is +0.02 (the first was run before the [steady field](#steady-and-unsteady-field) was exact; 0.85 gave &minus;0.04 then). The larger core hides the problem rather than solving it.

**Blade pulses.** The part of the pressure at 4 to 24/rev, middle thrust:

| | &mu; = 0.151, oc_fly / measured RMS | correlation | &mu; = 0.231, oc_fly / measured RMS | correlation |
|---|---|---|---|---|
| Nose, top (4 orifices) | 1.40 | 0.99 | 1.11 | 1.00 |
| Pylon, front (2) | 2.01 | 0.59 | 1.92 | 0.51 |
| Pylon and body at x/l 0.895 (10) | 0.48 | 0.72 | 0.38 | 0.50 |
| Pylon, aft end (1) | 1.23 | 0.17 | 1.15 | &minus;0.23 |
| Tail boom, top (3) | 1.06 | 0.99 | 0.95 | 0.98 |

The pulses are good on the nose and the tail boom, and not on the pylon. The correlations are after one shift common to all orifices of a condition, fitted on the nose and the tail boom: the measured pulses are 29&ndash;32&deg; of azimuth later than oc_fly's in all six conditions. The report has them 35&deg; (nose) and 28&deg; (tail boom) behind the blades, where oc_fly's are within about 6&deg; of the blade passage. Smith et al. [[32](#ref-32)] shift the same data by 252&deg; for a phase lag of the test, equivalent to 72&deg; with four blades, which would leave a difference of about 13&deg;. The lag is the same at every orifice, speed and thrust to within a few degrees, as one in the measurement would be, but that has not been established.

When you write a geometry by hand, place each blade's frame at its root cutout (see *Where the blade starts* under [Geometry File](#geometry-file)): this case first had its pitch hinge at the hub, needed 23&deg; of collective in hover instead of 10&deg;, and its moment trim diverged.

## References

The references are numbered in the order they are cited here. The [manual](pyhtml/theory.rst) has a list of its own, numbered separately; both are printed from `pyhtml/biblio.bib`.

<a id="ref-1"></a>[1] Brès, G. A., Brentner, K. S., Perez, G., and Jones, H. E., “Maneuvering Rotorcraft Noise Prediction,” *Journal of Sound and Vibration*, Vol. 275, No. 3–5, 2004, pp. 719–738. https://doi.org/10.1016/j.jsv.2003.07.005

<a id="ref-2"></a>[2] Spera, D. A., “Models of Lift and Drag Coefficients of Stalled and Unstalled Airfoils in Wind Turbines and Wind Tunnels,” NASA CR-2008-215434, Oct. 2008.

<a id="ref-3"></a>[3] Sharpe, P., and Hansman, R. J., “NeuralFoil: An Airfoil Aerodynamics Analysis Tool Using Physics-Informed Machine Learning,” arXiv:2503.16323 [preprint], 2025. https://doi.org/10.48550/arXiv.2503.16323

<a id="ref-4"></a>[4] Drela, M., “XFOIL: An Analysis and Design System for Low Reynolds Number Airfoils,” *Low Reynolds Number Aerodynamics*, edited by T. J. Mueller, Vol. 54, Lecture Notes in Engineering, Springer, Berlin, 1989, pp. 1–12. https://doi.org/10.1007/978-3-642-84010-4_1

<a id="ref-5"></a>[5] Kulfan, B. M., “Universal Parametric Geometry Representation Method,” *Journal of Aircraft*, Vol. 45, No. 1, 2008, pp. 142–158. https://doi.org/10.2514/1.29958

<a id="ref-6"></a>[6] Viterna, L. A., and Corrigan, R. D., “Fixed Pitch Rotor Performance of Large Horizontal Axis Wind Turbines,” *Large Horizontal-Axis Wind Turbines*, NASA CP-2230, 1982, pp. 69–85.

<a id="ref-7"></a>[7] Mack, L. M., “Transition and Laminar Instability,” NASA CR-153203 (JPL Publication 77-15), May 1977.

<a id="ref-8"></a>[8] Glauert, H., “The Effect of Compressibility on the Lift of an Aerofoil,” *Proceedings of the Royal Society of London, Series A*, Vol. 118, No. 779, 1928, pp. 113–119. https://doi.org/10.1098/rspa.1928.0039

<a id="ref-9"></a>[9] Harris, F. D., “Rotor Performance at High Advance Ratio: Theory versus Test,” NASA CR-2008-215370, Oct. 2008.

<a id="ref-10"></a>[10] Carpenter, P. J., “Lift and Profile-Drag Characteristics of an NACA 0012 Airfoil Section as Derived from Measured Helicopter-Rotor Hovering Performance,” NACA TN-4357, Sept. 1958.

<a id="ref-11"></a>[11] Jones, R. T., “Effects of Sweepback on Boundary Layer and Separation,” NACA TR-884, 1947.

<a id="ref-12"></a>[12] Weissinger, J., “The Lift Distribution of Swept-Back Wings,” NACA TM-1120, March 1947.

<a id="ref-13"></a>[13] Wickenheiser, A. M., and Garcia, E., “Aerodynamic Modeling of Morphing Wings Using an Extended Lifting-Line Analysis,” *Journal of Aircraft*, Vol. 44, No. 1, 2007, pp. 10–16. https://doi.org/10.2514/1.18323

<a id="ref-14"></a>[14] Theodorsen, T., “General Theory of Aerodynamic Instability and the Mechanism of Flutter,” NACA TR-496, 1935.

<a id="ref-15"></a>[15] Krasny, R., “Computation of Vortex Sheet Roll-Up in the Trefftz Plane,” *Journal of Fluid Mechanics*, Vol. 184, 1987, pp. 123–155. https://doi.org/10.1017/S0022112087002830

<a id="ref-16"></a>[16] Mangler, K. W., and Squire, H. B., “The Induced Velocity Field of a Rotor,” ARC R&M-2642, 1953.

<a id="ref-17"></a>[17] Conway, J. T., “Analytical Solutions for the General Non-Axisymmetric Linearized Actuator Disk,” AIAA Paper 2003-3521, June 2003. https://doi.org/10.2514/6.2003-3521

<a id="ref-18"></a>[18] Huang, J., “Potential-Flow Inflow Model Including Wake Distortion and Contraction,” Ph.D. Dissertation, Department of Mechanical Engineering and Materials Science, Washington University in St. Louis, St. Louis, MO, 2015. https://doi.org/10.7936/K74M92PW

<a id="ref-19"></a>[19] Fei, Z., “A Rigorous Solution for Finite-State Inflow throughout the Flowfield,” Ph.D. Dissertation, Department of Mechanical Engineering and Materials Science, Washington University in St. Louis, St. Louis, MO, 2013. https://doi.org/10.7936/K74T6GD6

<a id="ref-20"></a>[20] Landgrebe, A. J., “The Wake Geometry of a Hovering Helicopter Rotor and Its Influence on Rotor Performance,” *Journal of the American Helicopter Society*, Vol. 17, No. 4, 1972, pp. 3–15. https://doi.org/10.4050/JAHS.17.4.3

<a id="ref-21"></a>[21] Peters, D. A., and He, C. J., “Correlation of Measured Induced Velocities with a Finite-State Wake Model,” *Journal of the American Helicopter Society*, Vol. 36, No. 3, 1991, pp. 59–70. https://doi.org/10.4050/JAHS.36.59

<a id="ref-22"></a>[22] Hess, J. L., and Smith, A. M. O., “Calculation of Potential Flow About Arbitrary Bodies,” *Progress in Aerospace Sciences*, Vol. 8, 1967, pp. 1–138. https://doi.org/10.1016/0376-0421(67)90003-6

<a id="ref-23"></a>[23] van der Wall, B. G., Jung, S. N., Rajagopalan, G., Solis, E., and Castro, A., “Fuselage-Induced Velocity Model for LRTA, RTA, and HART Fuselages,” NASA CR-2015-218840, June 2015.

<a id="ref-24"></a>[24] Smith, M. J., Lim, J. W., van der Wall, B. G., Baeder, J. D., Biedron, R. T., Boyd, D. D., Jayaraman, B., Jung, S. N., and Min, B.-Y., “The HART II International Workshop: An Assessment of the State of the Art in CFD/CSD Prediction,” *CEAS Aeronautical Journal*, Vol. 4, No. 4, 2013, pp. 345–372. https://doi.org/10.1007/s13272-013-0078-8

<a id="ref-25"></a>[25] Yu, Y. H., Tung, C., van der Wall, B., Pausder, H.-J., Burley, C., Brooks, T., Beaumier, P., Delrieux, Y., Mercker, E., and Pengel, K., “The HART-II Test: Rotor Wakes and Aeroacoustics with Higher-Harmonic Pitch Control (HHC) Inputs—The Joint German/French/Dutch/US Project,” *58th Annual Forum of the American Helicopter Society*, Montreal, Canada, June 2002. https://doi.org/10.4050/VFS-F58-00084

<a id="ref-26"></a>[26] Caradonna, F. X., and Tung, C., “Experimental and Analytical Studies of a Model Helicopter Rotor in Hover,” NASA TM-81232, Sept. 1981.

<a id="ref-27"></a>[27] McCloud, J. L., III, Biggers, J. C., and Stroub, R. H., “An Investigation of Full-Scale Helicopter Rotors at High Advance Ratios and Advancing Tip Mach Numbers,” NASA TN D-4632, July 1968.

<a id="ref-28"></a>[28] Boxwell, D. A., Schmitz, F. H., Splettstoesser, W. R., and Schultz, K. J., “Helicopter Model Rotor-Blade Vortex Interaction Impulsive Noise: Scalability and Parametric Variations,” *Journal of the American Helicopter Society*, Vol. 32, No. 1, 1987, pp. 3–12. https://doi.org/10.4050/JAHS.32.1.3

<a id="ref-29"></a>[29] Harrington, R. D., “Full-Scale-Tunnel Investigation of the Static-Thrust Performance of a Coaxial Helicopter Rotor,” NACA TN-2318, March 1951.

<a id="ref-30"></a>[30] Mineck, R. E., and Gorton, S. A., “Steady and Periodic Pressure Measurements on a Generic Helicopter Fuselage Model in the Presence of a Rotor,” NASA TM-2000-210286, June 2000.

<a id="ref-31"></a>[31] Hillier, B. B., Stock, M. J., and Gharakhani, A., “Robust and Corrected Coefficients for the ROtor-Body-INteraction Body,” *AIAA Journal*, Vol. 59, No. 10, 2021, pp. 4281–4283. https://doi.org/10.2514/1.J060303

<a id="ref-32"></a>[32] Smith, M. J., Shenoy, R., Kenyon, A. R., and Brown, R. E., “Vorticity-Transport and Unstructured RANS Investigation of Rotor-Fuselage Interactions,” *35th European Rotorcraft Forum*, Hamburg, Germany, Sept. 2009. https://strathprints.strath.ac.uk/27435/
