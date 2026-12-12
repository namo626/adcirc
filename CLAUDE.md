# CLAUDE.md

This is ADCIRC with a research extension on branch `claude-dgcg`. The extension
solves the continuity equation with a discontinuous Galerkin (DG) method and the
momentum equations with ADCIRC's usual continuous Galerkin (CG) method. It is based
on Dawson & Proft (2002), and the DG code is ported from DG-SWEM. Unless stated
otherwise, "the method" below means this DG-CG coupling and not stock ADCIRC.

## Research context: read these first

- **`papers/dgcg.pdf`**: a 3-page summary of the method covering the math,
  discretization, subroutine map, and wet/dry treatment. Read it before proposing
  changes to the DG solver, the DG/CG coupling, wet/dry, or the momentum pressure
  terms. Equation numbers in this file, such as "(4)", refer to this PDF.
- Background papers in `papers/`. Read only the relevant ones, and read
  page ranges because they are long:
  - Dawson & Proft 2002: the original coupled CG/DG SWE method that this work extends.
  - Kubatko et al. 2006: hp-DG for SWE. This is the basis of DG-SWEM, the Dubiner
    basis, the quadrature, and the slope limiter.
  - Bunya et al. 2009: the RKDG wetting/drying scheme. "Eq. 24" and "Eq. 40" in the
    code and summary refer to this paper.
  - Luettich, ADCIRC v44 formulation: the CG momentum discretization, lumping,
    and the GWCE that this method replaces.

## The method in brief

- Equations: non-conservative 2D SWE with `H = b + ζ`, where bathymetry `b` (`DP`)
  is positive downward.
- Continuity: linear DG with the Dubiner modal basis, so the 3x3 elemental mass
  matrix is diagonal. The numerical flux is local Lax–Friedrichs. Elevation is
  stored as modal coefficients `ZE(dof, elem, stage)`.
- Momentum: linear CG with a lumped mass matrix. Because ζ_h is discontinuous, the
  pressure gradient is written weakly: the sum of elementwise gradients ∇_h ζ_h plus
  the interior-edge jump term `-g Σ_F <[ζ_h], w·n_F>`, eq. (4).
- Time stepping: forward Euler for DG, eq. (5) (`NRK = 1`; the SSPRK code from
  DG-SWEM was removed). Within step n, solve ζ^{n+1} from (ζ^n, u^n) first, then
  solve u^{n+1} from (ζ^{n+1}, u^n). The momentum equation uses only the *future*
  elevation in the pressure term (no time averaging) to stay consistent with forward
  Euler.
- Wet/dry: Bunya et al. 2009, applied at the *start* of each step:
  `ζ^{n+1} = ΛΠ_h{ MΠ_h ζ^n + Δt M^{-1} L(MΠ_h ζ^n, u^n) }`, eq. (6).
  Momentum redistribution (Bunya Eq. 24) is deliberately skipped because nodal CG
  velocity makes it ambiguous. ADCIRC's own wet/dry (`computeWettingAndDrying`) is
  bypassed when `DG_CONT` is set.

## How to enable

Set the last digit of `IM` in `fort.15` to 4, which sets `DG_CONT = .TRUE.`
(parsed in `src/read_input.F` and in `prep/presizes.F` for adcprep). A last digit
of 5 or 6 also enables DG, with constant or R-CLIPER rain via
`src/dg_precipitation.F90`. Rain is not covered by the summary PDF. It is a
continuity source in `RHS_DG_HYDRO` (it also falls on dry elements) plus an
implicit `-R u/H` momentum term in `Mom_Eqs_New_NC`. The optional fort.15
namelist `&dgRainControl rainRate=<mm/hr>, rainMomentum=<logical>,
rainStop=<s> /` sets the constant rate, turns the momentum term on or off, and
stops the rain at model time `rainStop` (the step containing it gets a
fractional rate, so the rain volume is exact); adcprep passes it through.
The mass check counts rain as a source. Use H0 ≈ 1e-4 m for rain runs: with
H0 = 1 mm, dried elements hold an immobile H0 film and the recession dries
far too early. Test cases: `rain_basin`, `rain_plane`, `rain_basin_stop`,
`rain_plane_stop` (see the README).

## Math → code map

| Concept | Location |
|---|---|
| DG state, allocation, quadrature, basis, edge data | `src/dg.F90` (`PREP_DG`, `CREATE_EDGE_DATA`, `QUADRATURE`, `ORTHOGONAL_BASIS`, `modal_to_nodal`) |
| Main DG step, eqs. (5)/(6) | `src/dg_integration.F90: DG_HYDRO_TIMESTEP` (called from `src/timestep.F` in place of `solveGWCE`) |
| Area integral `(∇v, F)_K` | `RHS_DG_HYDRO` |
| Interior edge flux `<F̂·n, v>` (LLF, wet/dry edge rules) | `INTERNAL_EDGE_HYDRO` |
| Elevation-specified (ocean) boundary edges | `ocean_edge_hydro` |
| Flux-specified boundary edges | `FLOW_EDGE_HYDRO` |
| Projection P: nodal `UU1/VV1` → Dubiner modes | `projectMomentum` (hard-coded linear Dubiner coefficients) |
| Positive-depth operator MΠ_h and wet/dry status update (Bunya Eq. 40) | `positive_depth` |
| Slope limiter ΛΠ_h | `SLOPELIMITER` |
| Pressure-jump term in eq. (4) → nodal `jumpX/jumpY` | `jump_EDGE_HYDRO` |
| DG → nodal `ETA2` (area-weighted average) and `NODECODE` | `WRITE_RESULTS` |
| Exact elevation at ocean boundary nodes for the pressure gradient | `computeOceanPressure` (overwrites `ETA2` at elevation-specified nodes) |
| Elementwise ∇_h ζ_h and the jump term in momentum | `src/momentum2d.F: Mom_Eqs_New_NC` (uses `ze_nodal`, then adds `3*dt*g*jumpX/Y` to `MOM_LV_X/Y` before the `TotalArea` normalization) |
| Element-based MPI halo exchange | `src/messenger_elem.F90` (`updater_elem_mod`); nodal exchange stays in `messenger.F` |
| Domain decomposition for DG element/edge data | `prep/decomp.F`, `prep/prep.F`, `prep/adcprep.F` (`DG_CONT` branches) |

### Key variables

- `ZE(k, j, s)`: modal elevation coefficients (dof k, element j, RK stage s).
  `ZE(:,:,1)` holds the current solution.
- `ze_nodal(3, elem, 1|2)`: discontinuous per-element vertex values at the old and
  new time levels. Momentum uses these instead of `ETA1/ETA2`.
- `NOFF`: elemental wet/dry flag ω_K (1 = wet). It is copied to `WDFLG` inside the
  DG solver.
- `NODECODE`: nodal wet/dry flag. With `DG_CONT` it is set only in `WRITE_RESULTS`.
- `TotalArea`, `MJU`: the wet area and the number of wet elements around each
  node. The lumped CG momentum load vector is divided by these. With `DG_CONT`
  they are recomputed from `NOFF` every step by `momentum_area` (end of
  `DG_HYDRO_TIMESTEP`), because `computeWettingAndDrying` is bypassed.
- `ETA2`: nodal elevation, used *only* for output and bottom friction
  (`nodalattr.F: apply2dbottomfriction`). It is not the DG solution.
- `PHI_CORNER`, `PHI_EDGE`, `PHI_AREA`: the Dubiner basis evaluated at element
  vertices, edge quadrature points, and area quadrature points.
- Edge connectivity: `NIEDS/NIEDN` for interior edges, `NEDEL` for the elements
  on each edge, `NEDNO` for the nodes on each edge, `NEDSD` for the local edge
  index, `COSNX/SINNX` for normals, and `XLEN` for lengths.

## Conventions and gotchas

- A modal ↔ vertex conversion for linear Dubiner appears inline in several places:
  `ZE1 = (z1+z2+z3)/3`, `ZE2 = -(z1+z2)/6 + z3/3`, `ZE3 = (z2-z1)/2`.
  Mode 1 is the element mean, so mass-conserving edits change only modes 2 and 3.
- Jump sign convention: `[ζ] = ζ⁻ − ζ⁺`, with `n_F` pointing from the interior (−)
  element to the exterior (+) element (`EL_IN → EL_EX`).
- The pressure gradient uses *exact* specified elevations at ocean-boundary nodes,
  not the weakly enforced DG values. The summary PDF notes that the DG values were
  inaccurate there.
- The debug checks (`check_bathy`, `check_element_depth`, `check_edge_depth`) are
  wrapped in `#ifndef NDEBUG`. `CMakeLists.txt` defines `NDEBUG` for Fortran in
  every build type except Debug, so these checks only run in Debug builds.
- `src/dg.F90` is a port from DG-SWEM, trimmed to linear (p=1) triangles: the
  higher-p, quadrilateral, 3D, p-adaptive and SSPRK code was removed. The Roe
  flux (`fluxtype=1`) is kept, though unused. Prefer small, targeted edits there.
- Fortran sources mix fixed form (`.F`) and free form (`.F90`). Match the form of
  the file you are editing.
- Ramps: the DG step takes its boundary ramp from upstream's `mod_ramp`
  (`rampsAt` at the old time level, forward Euler). `NRAMP > 1` (flux
  settling) is rejected with DG. With DG, velocity output is not masked at dry
  nodes (`VelDescript % ConsiderWetDry = .not. dg_cont` in `write_output.F`).
- Upstream PR branches: `namo626/dgcg-core` (IM 4) and `namo626/dgcg-rain`
  (IM 5/6, stacked on core), on upstream main, in worktrees under
  `.claude/worktrees/`. Their `src`, `prep`, `cmake`, `CMakeLists.txt` and
  `work/makefile` match this branch; keep them in step when the code changes.
  Upstream CI (PR #554) runs `pre-commit run --all-files` (including
  cmake-format) and builds the legacy makefile, so new source files must go
  into `work/makefile` as well as `cmake/`.
- Follow `FORTRAN_CONVENTIONS.md` for new code: upstream style rules, the exact
  lint/strict-build commands, project rules the linters miss, and a
  pre-commit checklist. Like this file, it stays out of upstream PRs.

## Build

CMake + Ninja in `build/`, using gfortran and NetCDF, with the `RelWithDebInfo`
build type:

```bash
cmake --build build            # builds adcirc, padcirc, adcprep
```

See `BUILD.md` for configuring from scratch. `work/` holds the legacy makefiles. They are
not used for development here, but upstream CI builds them (`build_legacy_*`).

## Testing / validation

The cases are in `tests/dgcg/`; see its README for details and current status.
Priorities, in order: wet/dry robustness and **local mass balance**, then
accuracy against analytical solutions. Matching GWCE results is *not* a goal.

```bash
python3 tests/dgcg/gen_cases.py                 # synthetic cases (lake_at_rest, bowl, beach)
tests/dgcg/run_case.sh bowl                     # serial run + mass/accuracy summary
tests/dgcg/run_case_mpi.sh 4 bowl               # adcprep + padcirc on 4 ranks
python3 tests/dgcg/compare_runs.py tests/dgcg/runs/bowl tests/dgcg/runs/bowl_np4
```

- `tests/dgcg/monitor.py` (run with `~/venvs/adcirc/bin/python`) is a read-only
  web page on port 8000 for watching runs from the LAN.
- Run-time options are in the optional fort.15 namelist
  `&dgControl massCheck=, traceNode=, traceStart=, limNoFlatTol= /`
  (`src/dg_control.F90`; adcprep passes it through). The test scripts append
  `massCheck=.true.` plus anything in `DG_CONTROL="..."`. The former
  `ADCIRC_DG_*` environment variables are gone; the README lists what each
  one is now fixed to.
- `massCheck=.true.` writes `dg_mass_balance.txt`, a per-step
  local/global mass residual (NRK=1 only; under MPI it sums over owned
  elements and rank 0 writes it). Residuals should stay at round-off.
- Parallel results should match serial bitwise or to round-off. Each DG element
  has exactly one computing rank (adcprep `decomp.F` STEP 9-DG-1/9-DG-3; DG.18
  `RESIDENT_EL` in `prep.F`); other ranks hold received copies.
- By default, `jump_EDGE_HYDRO` skips pressure-jump terms on edges with a dry
  neighbour. This is consistent with momentum being assembled over wet elements
  only, and it fixes the lake-at-rest instability.
- The explicit DG step needs a Courant number of about 1/3 or less on the
  smallest element. Time steps from ADCIRC/GWCE fort.15 files are usually far
  too large.
- Advection at open-boundary nodes is what destabilized the beach case.
  Momentum advection at elevation-specified boundary nodes is upwinded, and
  zero at inflow, which fixes it (central was unstable; upwinding every node
  was too diffusive).
- `traceNode=N` prints per-step momentum terms for one node. It is
  the quickest way to diagnose a local velocity blow-up. Under MPI, N is the
  full-domain node number and only its resident rank prints.
  `traceStart=t` (model seconds) delays tracing, because a trace
  from step 1 of a long run is gigabytes. Besides the pressure, jump and
  advection increments, it prints `H1`/`H2`, the friction coefficient and the
  wind increment.
- Slope limiter: front elements (a vertex belongs to both wet and dry elements)
  that the limiter would nearly flatten keep their unlimited slope
  (`limNoFlatTol`, default 0.1). Flattening them removes the
  pressure gradient and lets advection run away at draining nodes.
  `limNoFlatTol=-1` restores the original limiter.
- Frictionless wet/dry runs are a stress test: the front-spike and
  open-boundary instabilities disappear with quadratic friction (`beach_fric`).
- Linear DG continuity follows `NOLIFA=0`, not `NOLICAT` (the DG-SWEM
  convention). Use `NOLICA=0` to turn off momentum advection.
- Meteorological forcing works with DG: `Mom_Eqs_New_NC` adds atmospheric
  pressure (`PR2`) to the DG pressure gradient, and wind stress enters as in
  GWCE (tested with NWS=8 and NWS=12). Tidal potential (`TiP2`) is added the same
  way but has not been tested with DG, so the test cases use `NTIP=0`. Boundary
  type 52 is unsupported.
- Natural land boundaries (IBTYPE 20/21) depend on the GWCE to impose zero normal
  flow, so with `DG_CONT` momentum left the normal velocity free. Wind then drove
  flow into walls at nodes whose edges are all land edges until it blew up
  (`tests/dgcg/cases/islands`). `initializeBoundaries` (`src/mesh.F`) now maps
  20→0 and 21→1 in `LBCODEI` under `DG_CONT`, including the no-slip rule at sharp
  corners. A land
  segment listed twice, as in the original islands mesh, makes the essential
  condition rotate the same node twice and blows up at the first step.
- Nodal depth floor: `WRITE_RESULTS` floors nodal `ETA2` at `H0 - DP`. Next to
  steep elements (e.g. a one-element cliff), a wet element's linear surface can
  sit below the bed at a vertex, so the wet-element average gave
  `H2 = DP + ETA2` ≈ 0 or < 0. Momentum divides wind stress by `H1`/`H2`, so a
  node re-wetting with `H1` ≈ 0 jumped to 100+ m/s in one step and tripped the
  mass-violation abort (Galveston subdomain of the Ike run; synthetic
  cliff/plateau reproducer with tide plus rotating wind). Manning friction also
  uses `H**(1/3)`. The floor only acts at nodes already flagged dry, so the
  standard cases are bitwise unchanged.
