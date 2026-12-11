# DG continuity coupled with CG momentum (IM = 4)

# Description

This PR adds an alternative to the GWCE for 2DDI runs. The continuity equation is solved with a linear discontinuous Galerkin (DG) method, and the momentum equations are solved with ADCIRC's usual lumped continuous Galerkin (CG) method. This is the coupled CG/DG approach of Dawson & Proft (2002). It is selected with `IM = 4`, or with a fine-grained IM ending in 4 (e.g. `111114`).

The main benefit is **local mass conservation**. Each element's volume change equals the net flux through its edges, to round-off, and this holds through wetting and drying. GWCE runs do not conserve mass locally.

**Method**
- **Continuity:** linear DG on triangles with the orthogonal Dubiner basis, so the mass matrix is diagonal. It uses a local Lax–Friedrichs flux and forward Euler. The solver is ported from DG-SWEM (Kubatko et al. 2006) and trimmed to p = 1.
- **Wetting and drying:** Bunya et al. (2009), with a positive-depth operator, an elemental wet/dry status and a slope limiter, applied at the start of each step. ADCIRC's nodal wetting and drying is bypassed under DG.
- **Momentum:** the existing `Mom_Eqs_New_NC`. Because the elevation is discontinuous, the pressure gradient is the sum of the elementwise gradients plus a jump term on interior edges.
- **Boundaries:** elevation-specified boundary nodes use the exact boundary elevation in the pressure gradient, and momentum advection there is upwinded (zero at inflow).
- **Natural land boundaries (IBTYPE 20/21):** these impose zero normal velocity, like 0/1, because there is no GWCE to impose it weakly.
- **Time-step order:** within a step, ζⁿ⁺¹ is computed from (ζⁿ, uⁿ), then uⁿ⁺¹ from (ζⁿ⁺¹, uⁿ).

**Code**
- `src/dg.F90`: DG data, basis, quadrature and edge connectivity.
- `src/dg_integration.F90`: the DG time step (`dg_hydro_timestep`), which `timestep.F90` calls instead of `solveGWCE` and `applyWettingAndDrying`.
- `src/dg_control.F90`: `dg_cont` and the optional `&dgControl` namelist:
  - `massCheck` writes a per-step local and global mass residual;
  - `traceNode` / `traceStart` give a per-node momentum trace for debugging;
  - `limNoFlatTol` sets the limiter floor for wet/dry front elements.

  This module does not depend on the DG module, so adcprep can link it.
- `src/messenger_elem.F90` and `prep/`: element-based MPI halo exchange. adcprep gives every element exactly one computing subdomain and writes `PE*/DG.18`. Parallel results match serial to round-off.
- **Stock code:** changes are guarded by `dg_cont`. `Mom_Eqs_New_NC` uses the elementwise vertex elevations and adds the jump term. The velocity-output masking at dry nodes is turned off only under DG. The ramp comes from `mod_ramp` (`rampsAt` at the old time level).
- `CMakeLists.txt`: defines `NDEBUG` for Fortran outside Debug builds, so the DG consistency checks only run in Debug builds. No existing Fortran code uses `NDEBUG`.
- **Docs:** a new Special Features page (`docs/user_guide/special_features/dg_continuity.rst`), `IM = 4` in the parameter definitions, and `&dgControl` in the fort.15 namelist list.

**Unsupported combinations stop with an error:** `NRAMP > 1` (flux settling is not implemented for DG), `NOLICA = 2`, subgrid, and the conservative momentum forms (4th fine-grained IM digit 2 or 3).

## Type of change

- [ ] Bug fix (non-breaking change which fixes an issue)
- [ ] Bug fix with breaking change (fix or feature that would cause existing functionality to not work as expected)
- [ ] Update to existing feature to add new functionality
- [x] New feature (non-breaking change which adds functionality)
- [ ] Breaking change (feature that would cause existing functionality to not work as expected)
- [ ] Documentation update

# Issue Number

None.

# How Has This Been Tested?

**Stock runs are unchanged.** GWCE runs (IM = 0) of a quarter-annulus tidal case and a wetting/drying beach give bitwise-identical `fort.61`–`fort.64`, `maxele.63` and `maxvel.63` from this branch and from `main`.

**DG runs.** All cases use gfortran 13.3 with RelWithDebInfo, serial and 4-rank MPI.

| Case | What it tests | Result |
|---|---|---|
| lake at rest | well-balancing over variable bathymetry with dry areas | stays at rest; local residual ≤ 6e-19 m |
| parabolic bowl (Thacker; Bunya et al. 2009 §4.5) | moving shoreline, analytical solution | ζ relative L2 error ≈ 1.7e-2 at one period |
| sloping beach, with and without quadratic friction | tidal wetting and drying, open boundary | 2 days, stable |
| quarter annulus (Lynch & Gray) | tidal elevation boundary against the exact linear solution | ζ converges at about 2nd order in dx |
| Shinnecock Inlet | real mesh, tides, wetting and drying | 2 days at dt = 0.5 s, stable |

**Mass balance (`massCheck=.true.`)** is at round-off in every case:
- the relative global error (ΔV − inflow)/V₀ is at most 1.3e-14;
- the largest local residual per unit area is at most 1.6e-16 m.

**Serial vs. 4 MPI ranks:** bowl agrees to 2e-8 in ζ.

**Lint and build:**
- pre-commit (fortitude, fprettify) passes on all new and changed `.F90` files.
- The developer-mode build (`-DADCIRC_DEVELOPER_MODE=ON`) has no warnings in the new code.

**Note on developer mode:** with gfortran 13, `main` itself fails developer mode on an unused private `writeHA` in `harmonic_analysis.F90`. I built with `-Wno-error=unused-function` and did not touch that file.

**Not yet done:** an acceptance test in adcirc-testsuite (see below). Tidal potential, internal barriers and weirs, and hot start have not been tested with DG, and the docs say so.

# Relevant Publications (if applicable)

- Dawson, C., Proft, J. (2002). Discontinuous and coupled continuous/discontinuous Galerkin methods for the shallow water equations. *Comput. Methods Appl. Mech. Engrg.* 191, 4721–4746.
- Kubatko, E.J., Westerink, J.J., Dawson, C. (2006). hp discontinuous Galerkin methods for advection dominated problems in shallow water flow. *Comput. Methods Appl. Mech. Engrg.* 196, 437–451.
- Bunya, S., Kubatko, E.J., Westerink, J.J., Dawson, C. (2009). A wetting and drying treatment for the Runge–Kutta discontinuous Galerkin solution to the shallow water equations. *Comput. Methods Appl. Mech. Engrg.* 198, 1548–1562.

# Checklist:

- [x] My code follows the style guidelines of this project
- [x] I have performed a self-review of my code
- [x] I have commented my code, particularly in hard-to-understand areas
- [x] I have made corresponding changes to the documentation
- [x] My changes generate no new warnings
- [ ] I have added tests that prove my fix is effective or that my feature works
- [x] New and existing tests pass locally with my changes
- [x] My code is up-to-date and tested with changes from the latest version of `main`

## If any of the above are not checked, please explain why:

The adcirc-testsuite case is not ready yet; I will add it in a companion PR to adcirc-testsuite and link it here. The candidates are the lake at rest and the parabolic bowl: they are small, fast, and have exact solutions.

# Further comments

- **Why IM = 4:** `IM` already selects the continuity formulation, so DG continuity is another value of it. There is one wrinkle. `read_input.F` still has `IF (IMDig6 > 3) CBaroclinic = .TRUE.` for fine-grained IM. This was added in 2018, removed in 26dea38 when 2DDI baroclinic moved to `&densityControl`, and came back in 262f494. With this PR that legacy rule starts at a last digit of 5. If you would rather keep IM untouched, DG could be switched on with a `&dgControl` flag instead; I am happy to change it.
- **Time step:** the DG step is explicit and needs a Courant number of about 1/3 on the smallest element. Time steps from GWCE fort.15 files are usually far too large.
- **Scope of the DG code:** `dg.F90` was trimmed from the DG-SWEM port to what p = 1, forward Euler and triangles need. The Roe flux is kept but is not used (`fluxtype = 2`, LLF).
- A follow-up PR adds rainfall as a DG continuity source (IM = 5 and 6).
