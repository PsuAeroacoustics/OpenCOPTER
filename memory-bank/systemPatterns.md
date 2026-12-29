# System Patterns: OpenCOPTER

## Architecture Overview
OpenCOPTER follows a layered architecture:
```
Input (JSON/JSON5) → oc_fly (Python frontend) → C API → D Core Library
                                                                        ├─ Wake Dynamics
                                                                        ├─ Blade Element Analysis
                                                                        ├─ Inflow Models
                                                                        └─ Aerodynamic Forces
                                                                    ↓
                                                              VTK Output / Acoustics
```

## Core Components

### 1. Aircraft Model (`aircraft/`)
- **geometry.d**: Hierarchical frame tree (root → rotors/wings → blades)
- **input.d**: Flight condition inputs (collective, RPM, cyclic, freestream)
- **state.d**: Runtime state (per-rotor: `C_T`, `C_Q`, hub-moment coefficients `C_Mx`/`C_My`; per-blade: velocities, angles of attack, sectional `dC_*` arrays). **API note:** `C_Mx`/`C_My` are computed (`bladeelement.d:472-473`) and are exposed read-only at both layers — **C**: `oc_rotor_state_get_C_Mx/C_My` (P-001-S0); **C++**: `RotorState::get_C_Mx()/get_C_My()` (P-001-S1); tested at both layers (P-001-S2, 2026-09-26). **Invariant (P-001 deviation, 2026-09-26):** `RotorStateT` ctors (`state.d:195-214`) zero `C_T`/`C_Q`/`C_Mx`/`C_My` before the first sim step — required so the S2 tests' `==0.0` pre-step assertions hold. See slice `docs/archive/slices/P-001-S2.md` (close-out record) + plan `P-001` (`docs/archive/plans/P-001.md`).

### 2. Wake System (`wake.d`, `bladeelement.d`)
- Lagrangian vortex filament tracking
- Shed and release wake criteria configurable per rotor
- Half-cosine spanwise distribution for blade elements
- Chunked memory layout for SIMD vectorization

### 3. Inflow Models (`inflow/`)
- **huangpeters/**: Huang-Peters finite-state dynamic inflow; `streamtube.d` maps its field into the contracting wake in hover
- **winginflow.d**: Wing-induced velocity calculations
- **simplewing.d**: Simplified wing inflow for fast simulation

### 4. Airfoil Models (`airfoilmodels/`)
- **aerodas.d**: AeroDAS lookup table interpolation (Cl, Cd vs alpha, Mach)
- **c81.d**: Edgewise dynamic stall model (C81 polar format)
- **thinaf.d**: Thin airfoil theory (constant Cl_alpha, zero drag)
- **neuralfoil.d**: libNeuralFoil, tabulated over alpha and Reynolds number
- **compressibility.d**: Prandtl-Glauert, drag divergence and tip relief, around another model

### 5. Lift Models (`liftmodels/`)
- **steadylift.d**: Steady section loads
- **../vortexlattice.d**: Vortex lattice method for wing aerodynamics
- **../weissingerl.d**: Weissinger-L circulation of the blades, with the near wake

### 6. Math Utilities (`math/`)
- **sleef.d**: SLEEF SIMD math functions (trig, sqrt, etc.)
- **blas.d**: BLAS routines via OpenBLAS
- **lapacke.d**: LAPACK linear algebra solver bindings
- **vectorarray.d**: Vector array operations for blade elements

### 7. VTK Output (`vtk.d`)
- .vtu file generation for rotors, wings, wakes
- Wake field visualization (induced velocity, vorticity)
- Per-frame and per-simulation output modes

### 8. Velocities (`velocityfield.d`, `segments.d`, `sheetrollup.d`, `fuselage.d`)
- `velocityfield.d` sums every source of velocity (freestream, rotors, wings, fuselage) for every receiver
- `segments.d`: Biot-Savart sums over the vortex filaments
- `sheetrollup.d`: roll-up of the vortex sheet outboard of the circulation peak
- `fuselage.d`: source panels on a fuselage

### 9. Trim (in `oc_fly/source/simulate_aircraft.py`)
- Collective trim to match target C_T per rotor
- Iterative correction with convergence criteria

## Design Patterns Used

### Opaque Pointer / PIMPL Pattern
All complex types (OC_Aircraft, OC_Wake, OC_Inflow) use opaque pointers in the C API. Implementation details are hidden behind the ABI boundary.

### Factory Functions
Objects are created via factory functions (e.g., `oc_huang_peters_create`, `oc_aero_das_from_xfoil_polar`) rather than direct struct construction.

### Strategy Pattern for Inflow Models
`OC_Inflow` is an abstract interface implemented by different strategies:
- `OC_HuangPeters` - finite-state dynamic inflow
- `OC_NullInflow` - zero induced velocity
- `OC_WingInflow` - wing-induced flow

### Chunked SIMD Processing
Arrays are processed in chunks (`oc_chunk_size()`) aligned with CPU vector register widths. SLEEF provides vectorized math functions operating on these chunks.

### Frame Hierarchy
Frames form a tree structure for coordinate transforms:
```
Aircraft Root Frame
├── Rotor 1 Frame → Rotor 1 Geometry → Blades [0..N]
├── Rotor 2 Frame → Rotor 2 Geometry → Blades [0..N]
└── Wing 1 Frame → Wing Geometry → Parts [0..N]
```

## Data Flow

### Simulation Step (`oc_simulation_step`)
1. Move the frames and the blade stations
2. For each blade, sum the velocity of the previous step's wake, the wings, the fuselage and the freestream
3. Solve the circulation together with the airfoil tables, then the section loads
4. Release new wake elements and convect the wake with the inflow, wing, fuselage and freestream velocities
5. Solve the fuselage panels, if there is a fuselage and it is due
6. Update the inflow models from the new loads
7. Solve the wings' vortex lattices

Convergence is checked by the caller (oc_fly).

### Wake Update Flow
```
step (bladeelement.d)
    → compute_rotor_properties → compute_blade_properties (each blade)
    → update_wake (wake.d)
    → inflow.update (each rotor)
```

## Key Technical Decisions

### D Language Choice
- Garbage collection for complex data structures
- Built-in unit testing (`unittest` blocks)
- Compile-time metaprogramming for code generation
- Foreign function interface to C is seamless

### SIMD via SLEEF over Intrinsics
SLEEF provides auto-vectorizing functions that work across compilers without platform-specific intrinsics. This enables portable vectorization while maintaining performance.

### JSON over XML/JSON5 for Config
oc_fly uses JSON5 (with comments) for human-editable config files. Programmatic interfaces use standard JSON.

### VTK as Primary Visualization
VTK .vtu format provides:
- Cross-platform visualization (ParaView, VisIt)
- Native Python library support (PyVista)
- Standard CFD/CAE interchange format