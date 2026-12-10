# DG-CG test cases

Small serial cases for the DG-continuity / CG-momentum scheme (`IM=4`). They
focus on wetting/drying and local mass balance. Matching GWCE results is not a
goal here.

## Quick start

```bash
cmake --build build                      # from the repo root
python3 tests/dgcg/gen_cases.py          # writes cases/{lake_at_rest,bowl,beach,beach_fric,annulus}
tests/dgcg/run_case.sh lake_at_rest      # runs in tests/dgcg/runs/lake_at_rest
ADCIRC_DG_JUMPALL=1 tests/dgcg/run_case.sh lake_at_rest    # old jump-term behaviour, see below
python3 tests/dgcg/analyze.py tests/dgcg/runs/bowl          # re-analyze a run
tests/dgcg/run_case_mpi.sh 4 bowl        # adcprep + padcirc on 4 ranks, in runs/bowl_np4
python3 tests/dgcg/compare_runs.py tests/dgcg/runs/bowl tests/dgcg/runs/bowl_np4   # serial vs parallel
```

Parallel runs need `padcirc` and `adcprep` (`cmake -B build -DBUILD_PADCIRC=ON
-DBUILD_ADCPREP=ON`). `MPIRUN="mpirun --oversubscribe"` passes options to mpirun.
`compare_runs.py` reports the max difference of the global fort.63/fort.64, the
first record above `--tol`, wet/dry mismatches, and whether the worst node is on
a subdomain boundary.

`gen_cases.py CASE --dx DX` writes a different resolution to `cases/CASE_dxDX`
(used for the bowl and annulus convergence runs). Generated cases and `runs/` are
git-ignored. `quarterannular` and `shinnecock` are committed because they come
from [adcirc-testsuite](https://github.com/adcirc/adcirc-testsuite).

## Cases

| Case | Source | Tests | Friction |
|---|---|---|---|
| `quarterannular` | testsuite `adcirc_quarterannular-2d`, `IM` 0→4 | fully wet nonlinear baseline, tidal elevation boundary | quadratic, Cd 0.0025 (`NOLIBF=1`, as in the suite) |
| `annulus` | generated (Lynch & Gray quarter annulus, same geometry as the suite) | accuracy of a tidal elevation boundary against the exact linear solution; convergence in dx (`--dx 15240` = suite mesh) | linear, τ = 1e-4 s⁻¹ |
| `lake_at_rest` | generated (Bunya et al. 2009 §4.1) | well-balancing at wet/dry fronts: closed basin, ζ=0, emerged Gaussian island and dry beach. Exact solution: u=0, ζ=0 | none |
| `bowl` | generated (Bunya et al. 2009 §4.5, Thacker) | moving shoreline with an analytical solution; convergence in dx | none |
| `beach` | generated | tide running up a planar 1:2000 beach from an elevation boundary; mass balance with boundary fluxes | none |
| `beach_fric` | generated | `beach` with quadratic friction, Cd = 0.0025 (the realistic version; `beach` is the frictionless stress test) | quadratic 0.0025 |
| `shinnecock` | testsuite `adcirc_shinnecock_inlet` | real mesh with tidal flats | hybrid nonlinear (as in the suite) |
| `rain_basin` | generated | constant rain (`IM=5`, 100 mm/hr, 1 h) on a closed 2 km × 1 km basin whose east half is dry land (bed from 1 m below to 1 m above datum). Exact: V(t) = V(0) + R A t, local residuals at round-off | quadratic 0.0025 |
| `rain_plane` | generated | rain on a dry 200 m plane (slope 0.005) draining over a ramp into a closed reservoir; kinematic-wave solution h = min(R t, (R x/α)^{3/5}), α = √S₀/n on the plane | Manning n = 0.03 (fort.13) |
| `katrina` | testsuite `adcirc_katrina-2d` (only fort.15 committed) | real storm: western North Atlantic / Gulf mesh (8303 nodes), NWS=12 OWI wind and pressure, 8 tidal constituents on the open boundary, Coriolis, IBTYPE 20/21 coastline, 14 days | quadratic, Cd 0.0025 |
| `resonant_gulf` | generated | flat 315 km × 40 km channel, 100 m deep, closed at the head, M2 elevation (0.1 m) at the mouth; linear (NOLIFA=0, NOLICA=0). At 0.9 of a quarter wavelength the head amplitude is 6.1× the forcing, so numerical damping shows up strongly. Exact: Z = A cos(kx)/cos(kL), k² = (ω² − iωτ)/(gh). 48 cycles | linear, τ = 1e-5 s⁻¹ |
| `river_channel` | generated | river inflow: 10 km × 1 km channel, flat 5 m bed, 2 m²/s through an IBTYPE 22 inlet at x = 0, ζ = 0 at x = 10 km, walls along the sides. Exact: steady 1D backwater profile with advection (`gen_cases.river_steady`), q = 2 m²/s | quadratic 0.0025 |
| `river_dry` | generated | `river_channel` with the bed rising to 1 m above datum at the inlet, so the upstream 1.7 km (including the inlet) starts dry and the river has to wet it | quadratic 0.0025 |
| `rivers` | testsuite `adcirc_rivers` (only fort.15 committed) | two IBTYPE 52 rivers (0 and 10 m²/s) entering a mostly dry delta (6509 nodes, 76% of nodes start dry), ICS=2, 5 days | none (CF = 0, as in the suite) |
| `irene` | testsuite `adcirc_irene_holland_new` (only fort.15 committed; fort.14 needs a fix, see below) | real storm in a closed basin (Pamlico/Albemarle Sounds, 1069 nodes): NWS=8 Holland vortex, no open boundary, so volume is exactly constant; wind-driven drying of up to 17% of the nodes, 9 days | Manning n = 0.012 (fort.13) |

Changes to `shinnecock` relative to the suite: `IM=4`, `NTIP=0` and `NTIF=0`
(the DG path has no tidal potential term), `NRAMP=1` with `DRAMP=0.5`,
hot-start output off, and `DT` 3.0→0.5 s. The smallest inlet element has
h/c ≈ 2.3 s, so the suite's 3 s step is far above the explicit P1 DG limit;
it blows up within 200 s.

## Storm cases (`katrina`, `irene`)

Only the edited fort.15 files are committed. Fetch the rest with
`tools/fetch_testsuite.py`, which also resolves the Git LFS files. Katrina's
fort.2xx wind files are LFS, and the plain raw URL gives only a 130-byte pointer.
Then apply the Irene mesh fix:

```bash
python3 tools/fetch_testsuite.py adcirc_katrina-2d cases/katrina --skip fort.15 control fort.33
python3 tools/fetch_testsuite.py adcirc_irene_holland_new cases/irene --skip fort.15 control adcirc bal092011.dat
python3 tools/merge_land_segments.py cases/irene/fort.14 --write
python3 tools/fetch_testsuite.py adcirc_rivers cases/rivers --skip fort.15 control
```

`run_case.sh` and `run_case_mpi.sh` now copy `fort.2*` (met forcing) along with
fort.13/14/15.

Helper scripts in `tools/` (each has a usage docstring):

| Script | Purpose |
|---|---|
| `fetch_testsuite.py` | download an adcirc-testsuite case, resolving LFS files |
| `merge_land_segments.py` | merge land segments joined end to end (Irene mesh fix) |
| `edit_fort15.py` | set fort.15 values by their `! TAG` comment |
| `katrina_tide_fort15.py` | 45-day tide-only Katrina fort.15 with harmonic analysis |
| `noaa_harcon.py`, `noaa_harcon_katrina.json` | NOAA CO-OPS harmonic constants for 19 stations in the Katrina domain (fetched 2026-12-10) |
| `harmonics_vs_noaa.py` | fort.53 M2/K1 at those stations against NOAA, for several runs |
| `harmonics_ratio.py` | regional M2/K1 amplitude ratio and phase difference of two runs (Katrina mesh) |
| `limiter_stats.py` | summary of `dg_limiter_count.txt` (`ADCIRC_DG_LIMCOUNT=1`) |
| `gulf_table.py` | `resonant_gulf` errors against the exact solution, with convergence orders |

Changes relative to the suite:

- `katrina`: `IM` 511112→511114, `DTDP` 20→10 s (the smallest element has
  h/c ≈ 37 s, using depth + 3 m), `NTIP` 1→0 with `NTIF=0`, ASCII global
  output every hour. The suite's fort.22 starts with 48 blank 3-hour snaps,
  so the first 6 days are tide-only and the Mississippi landfall is near
  day 10.5.
- `irene`: `IM` 513113→513114, `ICS` 22→2, ASCII global output every hour.
  `DTDP` stays at 5 s (estimated limit about 16 s). ICS=22 (Mercator) is not
  supported by the DG solver: `PREP_DG` treats any `ICS /= 1` as CPP
  (`SFAC = cos φ0 / cos(Y/R)`), whereas CG momentum uses the ICS 20-24
  metric factors (`SFCT`, `SFCX`, `SFCY`, `SFMY`). DG continuity and CG momentum
  would then disagree.
- **Irene fort.14 fix.** The testsuite mesh splits its mainland boundary
  into IBTYPE 0 segments that are joined end to end (segment 3 ends at node 356,
  where segment 6 starts, and four more junctions like it). Each segment
  gives its end node a one-sided normal, and the segment read last wins. At
  node 356 the no-normal-flow condition then blocks only one of the two
  edges. A spurious local mode grows by about 5× every 75 s and saturates near
  0.2 m. This happens in **stock GWCE as well**. adcprep orders the segments
  differently, so serial and MPI disagree there by 0.09 m after 1 h (also in
  GWCE). Merging each segment whose last node is the first node of another
  segment of the same type into one segment fixes both: serial and 4 ranks
  then match to 1e-16, and the mode is gone. Katrina's 44 segments share no
  endpoints.

Results (2026-12-10, build of `76cb782`):

| Run | Wall time | max \|global err\|/V0 | max \|r_K\|/A_K | Serial vs MPI (fort.63 / fort.64) |
|---|---|---|---|---|
| `katrina` serial | 1771 s | 1.3e-14 | 4.8e-16 m | — |
| `katrina` 16 ranks | 187 s | 1.7e-15 | 4.8e-16 m | 2.1e-2 m / 1.0e-3 m/s |
| `katrina`, NTIP=1, 16 ranks | 231 s | 1.8e-15 | 4.7e-16 m | — |
| `irene` serial | 345 s | 6.6e-15 | 2.3e-16 m | — |
| `irene` 4 ranks | 124 s | 1.5e-15 | 2.3e-16 m | 1e-12 / 1e-11 (ASCII precision) |

- Katrina against stock GWCE (same inputs, `IM=511112`, DTDP 20 s, 8 ranks).
  This is a sanity check, not a target. In the northern Gulf
  (92-86°W, 28.5-31°N) the peak surge is 3.52 m with DG and 3.65 m with GWCE,
  at the same node (Bay St. Louis), and the peak times agree to within 1 h. For
  nodes whose GWCE peak is above 1 m, the DG peak is 0.10 m lower on average.
  With NTIP=1 the Gulf peak is 3.59 m vs 3.69 m. The tidal potential changes the
  DG solution by 0.09 m rms and does not change the DG-GWCE agreement (0.127 vs
  0.131 m rms over all nodes and times). This is the first run of `TiP2` under
  DG. The Gulf of Maine tidal peaks were up to 1.9 m lower with DG than with
  GWCE. That turned out to be mostly GWCE over-predicting; see "Tides on the
  Katrina mesh" below.
- Katrina serial vs 16 ranks: the difference is 1e-15 at 1 h. It first rises at
  1 m-depth land-boundary nodes (Jamaica, Cuba, Hispaniola, Mississippi coast),
  grows about 100× per hour for the first few hours, then saturates near 3e-4 m/s
  and 2 cm. No wet/dry mismatches. This looks like round-off flipping a
  threshold branch at very shallow nodes, not a structural difference. Which
  branch it is has not been determined.
- Irene against GWCE (both with the fixed mesh and ICS=2): peak 3.37 vs 3.41 m,
  minimum −3.36 vs −3.63 m (setdown), 0.07 m rms over all nodes and times. At
  most 179 nodes are dry with DG (159 with GWCE), around day 6.6.

### Tides on the Katrina mesh (2026-12-10)

The question was why DG's tide on the Katrina mesh is smaller than GWCE's in
the shelf seas. Setup: tide only (NWS=0, NTIP=1, 8 constituents on the
boundary), 45 days. ADCIRC harmonic analysis of elevation (fort.53) ran over
days 15-45 for Q1, O1, K1, N2, M2 and S2. P1 and K2 can't be separated from
K1 and S2 in 30 days, so they were left out. The results were compared with
NOAA CO-OPS harmonic constants at the nearest mesh node. The inputs are made
from the testsuite fort.15 by these edits: NWS=0, so the WTIMINC line and the
NOUTW/NSTAW/NOUTGW lines are removed (ADCIRC doesn't read them when NWS=0);
RNDY=45; `THAS THAF NHAINC FMV = 15 45 <300 s in steps> 0`;
`NHASE NHASV NHAGE NHAGV = 0 0 1 0`.

M2 amplitude (m) and Greenwich phase (deg):

| Station | NOAA | GWCE (DT 20 s) | DG (DT 10 s) |
|---|---|---|---|
| Eastport ME | 2.65 / 98 | 3.20 / 38 | 2.85 / 63 |
| Bar Harbor ME | 1.57 / 92 | 1.67 / 38 | 1.51 / 60 |
| Portland ME | 1.38 / 102 | 1.61 / 49 | 1.44 / 70 |
| Boston MA | 1.37 / 109 | 2.10 / 56 | 1.74 / 74 |
| Atlantic City NJ | 0.58 / 356 | 0.58 / 355 | 0.55 / 359 |
| Charleston SC | 0.77 / 10 | 0.69 / 6 | 0.66 / 357 |
| Bermuda | 0.37 / 359 | 0.36 / 357 | 0.35 / 358 |

- **In the Gulf of Maine both models are too large and too early, and DG is
  closer to the observations in amplitude and phase.** On this coarse mesh
  (smallest element about 4.6 km) GWCE over-amplifies the near-resonant
  semidiurnal tide. In the Gulf of Maine (>100 m deep), DG's M2 is 0.84 of
  GWCE's and 16° later. Elsewhere the two agree: 0.96-0.99 in amplitude and
  within 1.5° in phase. The phase reference is correct, because stations fed
  directly from the open boundary match NOAA (Atlantic City, Bermuda).
- K1 is about 0.74 of observed at the median station in both models, so that
  error comes from the boundary forcing or the mesh, not the solver.
- Time stepping is not the cause:
  - DG with DT 5 s instead of 10 s: M2 changes by less than 0.1% everywhere.
  - DG with SSP(3,2) (`ADCIRC_DG_RK=3,2`) instead of forward Euler: also less
    than 0.1%.
  - GWCE with DT 10 s instead of 20 s: also less than 0.1%.

  The difference is in the spatial discretization.
- The slope limiter is active nearly everywhere (`ADCIRC_DG_LIMCOUNT=1`, 3
  tide-only days, serial). The median element is limited on 83% of steps,
  with a median vertex change of 0.55 mm. In the Gulf of Maine (>100 m) it is
  46% of steps and 0.8 mm; in the deep Atlantic, 51% and 0.2 mm.
- The limiter can't be switched off to measure its share of the difference.
  `ADCIRC_DG_LIMITER=front` and `off` both blow up within 6.5 h, with forward
  Euler and with SSP(3,2) alike. The blow-up starts on the steep south coast of
  Hispaniola (node 5798, 85 m deep next to a 1 m node), away from any wet/dry
  front. Unlimited P1 DG coupled to CG momentum is unstable at steep coastal
  bathymetry here.
- The synthetic `resonant_gulf` case (next section) does not reproduce the
  difference. The cause must be something the gulf lacks; see the end of the
  next section.

### Resonant gulf (2026-12-10)

```bash
for d in 40000 20000 10000 5000 2500; do python3 gen_cases.py resonant_gulf --dx $d; done
./run_case.sh resonant_gulf_dx20000                # analyze.py prints the errors
python3 tools/gulf_table.py runs/gulf_*_dx*        # table with convergence orders
```

The GWCE runs use the same inputs with `IM=0`. Errors are measured over the last
of 48 cycles. The head amplitude is relative to the exact 0.610 m. The phase error
is negative if the model lags. ζ rms is over interior nodes, relative to the head
amplitude. The Gulf of Maine on the Katrina mesh has a median edge of 17.6 km,
which is close to the dx = 20 km row.

Structured mesh:

| dx (km) | DG default (FE, limiter) | DG, limiter off (FE) | GWCE | ζ rms: DG / DG no limiter / GWCE |
|---|---|---|---|---|
| 40 | 1.0061, −2.59° | 1.0278, −0.79° | 1.0284, −0.61° | 4.0e-2 / 2.2e-2 / 2.3e-2 |
| 20 | 1.0017, −0.58° | 1.0070, −0.22° | 1.0069, −0.15° | 8.9e-3 / 5.4e-3 / 5.4e-3 |
| 10 | 1.0004, −0.14° | 1.0018, −0.05° | 1.0017, −0.04° | 2.1e-3 / 1.3e-3 / 1.3e-3 |
| 5 | 1.0002, −0.04° | 1.0004, −0.01° | 1.0004, −0.01° | 5.4e-4 / 3.5e-4 / 3.4e-4 |
| 2.5 | 1.0000, −0.01° | 1.0001, −0.00° | 1.0001, −0.00° | 1.4e-4 / 8.8e-5 / 8.4e-5 |

- Every variant converges at second order in ζ. SSP(3,2) gives the same
  numbers as forward Euler, with or without the limiter.
- Unlimited DG and GWCE are almost identical. The limiter makes DG slightly
  more damped: at 20 km the head amplitude is 0.5% lower and 0.4° later, and ζ
  rms is 1.7× larger. Here the limiter acts rarely: the median element is
  limited on 4% of steps at 20 km and 1% at 5 km, compared with 46-83% on the
  Katrina mesh.
- The spin-up matters. The free resonant mode decays only as exp(−τt/2). With
  12 cycles, every scheme and every dx gave 0.973 and −4.2°. That error was
  the leftover transient, not discretization error, and it is why the default
  is now 48 cycles.

Irregular mesh (interior nodes jittered by 0.25 dx; `case_resonant_gulf(...,
jitter=0.25)`, not exposed on the command line):

| dx (km) | DG FE + limiter | DG FE, limiter off | DG SSP(3,2) + limiter | DG SSP(3,2), limiter off | GWCE |
|---|---|---|---|---|---|
| 40 | 1.0055, −2.80° | 1.0269, −3.50° | 1.0059, −2.81° | 1.0270, −3.52° | 1.0311, −0.90° |
| 20 | 1.0007, −0.75° | 1.0596, +7.13° (growing) | 1.0013, −0.74° | 1.0078, −0.33° | 1.0080, −0.22° |
| 10 | 1.0009, −0.14° | **blows up** (step 98) | 1.0009, −0.11° | 1.0019, −0.05° | 1.0020, −0.05° |
| 5 | 0.9998, −0.04° (ζ rms 1.2e-3) | **blows up** | 1.0001, −0.03° (6.8e-4) | 1.0004, −0.02° (7.0e-4) | 1.0005, −0.01° (3.5e-4) |

- **Forward Euler with unlimited P1 DG is unstable on an irregular mesh**, even
  with a flat bottom and linear equations. With forward Euler the limiter
  provides stability, not only monotonicity. SSP(3,2) without the limiter is
  stable here. The Katrina blow-up with SSP(3,2) and no limiter must therefore
  have another cause (steep bathymetry, nonlinear terms, wet/dry).
- On the irregular mesh the DG ζ error is about 2× GWCE's at 5 km. With forward
  Euler and the limiter, convergence from 10 to 5 km drops to order 0.9.
- **Neither gulf reproduces the Katrina Gulf of Maine difference.** There DG's
  M2 is 0.84 of GWCE's; here they agree within 0.7% at the same resolution.
  The gulf has none of these Katrina features: variable and steep bathymetry,
  nonlinear terms (NOLIFA=2, quadratic friction, advection), wet/dry, Coriolis,
  or an open-ocean boundary. One of them must cause the difference.

### Katrina tides with linear settings (2026-12-10)

These are the same 45-day tide-only runs (8 ranks each), changed with
`tools/edit_fort15.py`:

- L1: `NOLIFA=0 NOLICA=0 NOLICAT=0`. Continuity is linear, there is no
  advection, and quadratic friction is kept with the depth fixed at DP.
- L2: L1 plus `NOLIBF=0` with τ = 1e-5 s⁻¹.

Gulf of Maine (>100 m) M2, DG/GWCE (`tools/harmonics_ratio.py`):

| Run | amplitude | phase |
|---|---|---|
| fully nonlinear | 0.835 | +16.4° |
| L1 | **0.836** | +2.5° |

The other regions are within 3% (Bay of Fundy 0.84 in L1).

- **The amplitude gap does not come from the nonlinear terms.** Linear
  continuity and no advection leave it unchanged. Only the phase difference
  shrinks. Both runs have mass at round-off.
- L2 could not be compared. GWCE blew up at day 2 (η = −20 m at a shallow node).
  With such weak friction and no wetting/drying under NOLIFA=0, the resonant
  shallow areas grow without bound. DG finished, held up by its positive-depth
  operator.
- The limiter's share could not be measured on this mesh. DG L1 with SSP(3,2)
  and `ADCIRC_DG_LIMITER=off` also blows up within 12 h. So the instability
  needs neither nonlinear terms nor forward Euler. The first warning is at node
  2898 (north of Hispaniola, 16 m deep), then nodes 3262 (Turks and Caicos,
  213 m) and 5798 (south of Hispaniola, 85 m), all near steep island slopes and
  far from the Gulf of Maine.
- Still open: the limiter on an irregular mesh (on the jittered gulf it
  roughly doubled the ζ error, though it did not change the head amplitude),
  Coriolis, variable bathymetry, and the ocean-boundary treatment. A regional
  switch would test the limiter directly: no limiting inside a box such as the
  Gulf of Maine, normal limiting elsewhere.

## Rain

The last digit of `IM` set to 5 gives constant rain over the whole domain, and 6
gives R-CLIPER rain (`NWS=20` only). Rain is a source `R` in the DG continuity
equation. With rain on, momentum also gets `-R u/H` for rain falling with zero
horizontal momentum. It is treated implicitly, like linear friction. An optional
fort.15 namelist sets the constant rate and turns the momentum term on or off.
adcprep copies it to the subdomain fort.15 files:

```
&dgRainControl rainRate=100.0, rainMomentum=.true. /
```

`rainRate` is in mm/hr (default 25.4, i.e. 1 in/hr). `rainMomentum` defaults to `.true.`.
`rainStop` (model seconds since cold start, default never) stops rain of any
type. The step that contains `rainStop` gets the fraction of its rain that falls
before it (`set_rain_time`), so the rain volume is exact.

Rain also falls on dry elements. It raises their mean (mode 1). A dry element
whose depth is uniform at H0 becomes wet at the next step's `positive_depth`,
once every vertex is deeper than H0 + 1e-5. That is how a dry plane starts to
flow.

Results (serial; 4 MPI ranks match bitwise in fort.63):

- `rain_basin`: global error 2e-14·V0, max |r_K|/A_K 6e-17 m, and
  |ΔV − R A t|/(R A t) 4e-12. The whole dry half wets and drains toward the
  basin. Nodes on the east wall (the divide, where h → 0) are written as dry
  because their nodal depth sits at the H0 floor.
- `rain_plane` (dx = 5 m, H0 = 1 mm, 100 mm/hr, t_c = 954 s). `analyze.py`
  compares h on 10 m ≤ x ≤ 190 m and q = uH at x = 180 m with the kinematic
  wave. At steady state the relative L2 error in h is 1.3% and q is within 1%.
  On the rising limb the error is about H0, from the initial H0 film on the dry
  plane (relative L2 0.62 at t = 0.06 t_c with H0 = 1 mm, 0.085 with
  H0 = 1e-4). Near the slope break at x = L the solution departs from the
  kinematic wave, as expected (drawdown over the ramp), and the foot node is
  written as dry. The `-R u/H` term changes h by < 0.1% here, because friction
  dominates.
- `rain_basin_stop` (1 h rain, 2 h drainage): mass as in `rain_basin`,
  and the volume stays constant after the stop. The wet element count falls
  from 1600 to 968 as the land drains. On 4 ranks, one node flips wet/dry at
  t = 2.8 h. That is serial/MPI round-off (already present without rain:
  bowl differs by 1e-8) crossing the drying threshold.
- `rain_plane_stop`: rain stops at 1.5 t_c, between two steps, and the run
  continues to 5.5 t_c. Kinematic recession: h(x, t) solves
  x = α h^{5/3}/R + (5/3) α h^{2/3} (t − t_stop). q at x = 180 m tracks it to
  within 2% for as long as the plane stays wet. **With H0 = 1 mm the plane dries
  too early.** The drying front runs about 2× faster than the exact h = H0
  contour, and the whole plane is dry by 4.3 t_c, while the exact depth at
  x = 180 m is still 2 mm. Refining to dx = 2.5 m does not change this. With
  H0 = 1e-4 the relative L2 error stays below 8% to 5.5 t_c. Cause: an element
  that dries keeps an H0 film and sends nothing downstream, whereas in the
  kinematic wave water shallower than H0 keeps flowing. The H0 film acts as
  immobile depression storage that starves the elements below it. For pluvial
  runs, H0 sets the accuracy of the recession. **Use H0 ≈ 1e-4 m for rain
  runs**; letting thin dry elements drain is left as possible future work.

## Rivers (specified-flux boundaries)

Specified normal flux boundaries (IBTYPE 2, 12, 22 and 52, and the baroclinic
1xx variants) work with `DG_CONT`. fort.15 periodic constituents (`NFFR > 0`)
and fort.20 time series (`NFFR = 0`) both work, with the `DRAMPExtFlux` ramp.

- **Continuity.** `FLOW_EDGE_HYDRO` sets the outward edge flux to −Q_N, with
  Q_N (positive into the domain, per unit width) linear along the edge between
  its two nodes. Q_N is ADCIRC's `QN1`, the flux at tⁿ computed by
  `applyFluxBoundaryConditions`, so the DG step and momentum see the same
  forcing and ramp. `CREATE_EDGE_DATA` stores the flow-boundary indices of each
  flux edge's nodes in `NFEDQ`. With ICS=2 the flux is scaled by
  √((SFAC·n_x)² + n_y²), so the physical discharge is exact. Net outflow
  is clipped to the water above H0 in the element: a dry element takes inflow
  (a river can wet a dry channel) but gives nothing.
- **Momentum.** 2, 22 and 52 become LBCODEI 12: essential normal velocity
  −QN2/H2 and **zero tangential velocity**. A subcritical inflow needs the
  tangential velocity specified too. With free slip (LBCODEI 2,
  `ADCIRC_DG_FLUXSLIP=1`) the tangential velocity at the `river_channel` inlet
  grows to −2 m/s and drives a jet along one wall, and the L2 error in ζ is
  7.4e-3 instead of 1.4e-4. The normal velocity is **capped at √(gH)**. A
  specified flux can only set a subcritical inflow; on a thin film Q/H is
  supercritical. In `river_dry` the inlet is dry when the river starts, and
  without the cap the node next to it reached 20 m/s at t = 770 s and the run
  aborted. Upwinding all advection (`ADCIRC_DG_ADVUPWIND=all`) did not help,
  but turning advection off did. The DG edges still inject the full Q, so the
  inlet depth builds until the cap stops acting. In `river_channel` the cap
  never acts: the output is bitwise unchanged.
- **IBTYPE 52** is plain specified flux. The radiation term and
  `FluxSettlingTime` are ignored. With fort.20, 52 nodes need a line in each
  snapshot, as adcprep (`PREP20`) already assumes. IBTYPE 32 is rejected at
  start-up.
- **Junction nodes.** A river segment's end node is usually also the end of a
  land segment. ADCIRC drops the repeated node from the momentum list only
  when the two segments are consecutive in fort.14. In `adcirc_rivers` they are
  not, and both entries would be essential, which rotates the node twice.
  Under `DG_CONT`, `dedupMomentumBoundary` (`mesh.F`) keeps one entry per node,
  by priority: flux > other special types > essential land > natural land.
  **Exception:** if the land normal at the junction is within 45° of the
  river normal (an inlet cut into a straight coastline, as in
  `adcirc_rivers`), the land condition wins. With the river condition, the
  junction node got the full inflow velocity normal to the wall. The linear
  velocity then drained the element next to the zero-flux land edge: ζ fell
  0.4–0.5 m at both ends of the inlet, the wall node beyond dried, and a
  2.5 m/s return flow ran along the shoal toward the corner (no advection in
  that run, so nothing physical drives it). In `river_channel` the inlet meets
  the side walls at 90°: LBCODEI 12 already gives zero velocity normal to the
  wall there, so the river entry is kept and the runs are unchanged.
- **Cold start.** `QN1 = 0` at the first step, so the first DG step injects
  nothing. With a ramp this does not matter.

Results (serial, dx = 100 m unless noted; steady state at 23 h; L2 and max
over x ≥ 500 m):

| Run | max \|global err\|/V0 | max \|r_K\|/A_K | L2(ζ) | max\|err\| | ζ(0) vs exact | q at 2/5/9 km |
|---|---|---|---|---|---|---|
| `river_channel` | 6.4e-15 | 1.3e-16 m | 1.4e-4 m | 4.2e-4 m | 0.0796 / 0.0799 | 2.000 / 2.000 / 2.000 |
| `river_channel` dx = 50 | 1.1e-14 | 1.3e-16 m | 6.5e-5 m | 1.9e-4 m | 0.0797 / 0.0799 | 2.000 / 2.000 / 2.000 |
| `river_dry` | 1.1e-14 | 3.0e-16 m | 2.0e-3 m | 1.3e-2 m | 2.161 / 2.194 | 1.998 / 1.997 / 2.000 |
| `river_dry` dx = 50 | 1.7e-14 | 3.0e-16 m | 9.2e-4 m | 6.9e-3 m | 2.180 / 2.194 | 1.999 / 1.999 / 2.000 |
| `river_dry`, NOLICA=0 (exact without advection) | 1.3e-14 | 2.9e-16 m | 3.1e-3 m | 1.6e-2 m | 2.165 / 2.196 | 1.994 / 1.996 / 1.999 |

Both cases converge at about first order in dx. The largest error in
`river_dry` is at the inlet, where the bed slopes and the flow starts on dry
ground. The same `river_channel` with the flux from a fort.20 time series
(`NFFR = 0`, constant 2 m²/s) matches the constituent run bitwise.

`rivers` (testsuite `adcirc_rivers`, IBTYPE 52 as plain flux, 5 days, DT = 4 s):
serial 715 s, 4 ranks 280 s, and serial vs 4 ranks identical (fort.63/64
difference 0, no wet/dry mismatches). Max |global err|/V0 6e-15, max
|r_K|/A_K 2.5e-16 m. Against the suite's GWCE control output (`control/`,
fetched with `fetch_testsuite.py adcirc_rivers/control`), which uses 52 with
radiation:

| t | rms ζ diff | max \|diff\| | mean ζ DG / GWCE |
|---|---|---|---|
| 12 h | 0.19 m | 0.46 m | 0.147 / 0.009 |
| 24 h | 0.22 m | 0.56 m | 0.161 / 0.008 |
| 72 h | 0.016 m | 0.16 m | 0.007 / 0.007 |
| 120 h | 0.017 m | 0.19 m | 0.005 / 0.007 |

Wet nodes 1549 in both. Max elevation: 1.04 m (DG) vs 0.98 m (GWCE), rms
difference 0.04 m. The early difference is the start-up transient: the flux
ramps to 22,000 m³/s in about 0.1 day. In GWCE the 52 radiation term lets the
start-up waves out through the river boundaries. Plain flux reflects them, and
in this frictionless run they ring as a basin seiche of about ±0.1 m that is
still visible at 5 days (all nodes move together). The largest late
differences are at the wall nodes next to the inlet (332, 518). Before the
junction exception the corners were 0.5 m off and 2 wall nodes were dry
(rms 0.03 m at 120 h).

## Web monitor

`monitor.py` serves a read-only page for watching runs from any machine on
the LAN. It needs numpy and matplotlib (the `~/venvs/adcirc` venv):

```bash
~/venvs/adcirc/bin/python tests/dgcg/monitor.py      # prints the local and LAN URLs
# options: --runs DIR [DIR ...] (default tests/dgcg/runs)  --port 8000  --host 0.0.0.0
```

It lists every directory with a `fort.14` up to two levels below each
`--runs` root. For the selected run it shows:

- state (running / finished / aborted / stopped), progress, wall time and ETA,
  taken from `log.txt` and the running `adcirc` process;
- mass-balance plots from `dg_mass_balance.txt`;
- elevation, speed (optionally with arrows), total depth, bathymetry and, for
  the bowl, the error against the exact solution, for each `fort.63`/`fort.64`
  snapshot. Dry areas are grey. Drag on the plot to zoom;
- the tail of `log.txt`.

The page refreshes every 3 s while the run is going (every 10 s otherwise).
The server binds to all interfaces and has no login, so use it only on a
trusted network. It never writes files or starts processes. If another machine
can't connect, open the port in the firewall:
`sudo ufw allow from 192.168.8.0/24 to any port 8000 proto tcp`.

## Diagnostics

The following environment variables are read at the first time step
(`dg_integration.F90`):

- `ADCIRC_DG_MASSCHECK=1` writes `dg_mass_balance.txt`, one row per step. It
  needs `NRK=1`. Under MPI, rank 0 writes it: `r_K` is evaluated for
  the elements each rank owns (`RESELEM`, from DG.18), and the totals are
  reduced across ranks, so the file has the same meaning as in serial.
  - Local residual per element:
    `r_K = A_K (ζ̄_K^{n+1} − ζ̄_K^n) + Δt Σ_{e∈∂K} ±Φ_e`.
    Here `Φ_e = ∫_e F̂·n ds` is computed once per edge from the same `F̂` the
    solver uses, so `r_K = 0` means each element's mass change equals its
    single-valued edge fluxes. Any change to mode 1 from the positive-depth
    operator or the limiter shows up here.
  - Global: `V(t) − V(0) − ∫ (net boundary inflow) dt`.
  - With rain, the mode-1 increment from rain, `Δt Σ_i SRFAC(1,i,K) R_K`, is
    subtracted from `r_K`, and the cumulative rain volume is a source in the
    global balance.
  - Columns: `it time V dV cum_inflow global_err rel_global_err max|r_K|/A_K sum|r_K| n_wet cum_rain`.
    `dV` and `cum_rain` are printed to 6 digits; use `V` for precise checks.
- `ADCIRC_DG_JUMPALL=1` restores the original eq. (4) jump term, summed over
  every interior edge. By default, edges with a dry neighbour are skipped
  (this used to be the opt-in `ADCIRC_DG_JUMPSKIP=1`). Momentum is assembled
  over wet elements only, and `TotalArea` is the wet area, so the consistent
  weak form keeps only the jumps on edges inside the wet region. With the old
  edge set, jump forcing from dry elements is divided by the wet area alone,
  which drives the front instability.
- `ADCIRC_DG_AREACHECK=1` writes `dg_area_check.txt` (serial only), one row per
  step. Columns: `it time n_undivided n_mismatch max|u| node TotalArea(node)
  wetArea(node) nodecode(node) n_wet_elem n_elem`. `n_mismatch` counts the
  nodes whose wet area changed during the step's DG update. `max|u|` is taken
  from the previous momentum solve.
- `ADCIRC_DG_OCEANP=exact|dg|bjump` (**experimental**) sets how the momentum
  pressure gradient treats elevation-specified boundary nodes (`ocean_p_mode`
  in `dg.F90`):
  - `exact` (default, the original): the element gradient uses the specified
    elevation at boundary vertices.
  - `dg`: DG vertex values with no boundary term. This is inconsistent; see
    the annulus results below.
  - `bjump`: DG vertex values plus a boundary jump −g⟨ζ_h − ζ_bc, w·n⟩ on
    ocean edges, i.e. eq. (4) with ζ_bc as the exterior trace.
- `ADCIRC_DG_OCEANCHECK=1` writes `dg_ocean_check.txt` (serial). Each row gives
  the max and rms of |ζ_DG − ζ_bc| over ocean-edge vertices of wet elements at
  t^{n+1}, and where the max is.
- `ADCIRC_DG_OBNOADV=1` (**experimental**) drops momentum advection in elements
  that touch an elevation-specified boundary node.
- `ADCIRC_DG_ADVUPWIND=off|ob|all` upwinds momentum advection at
  elevation-specified boundary nodes (`ob`, **default**) or at every node
  (`all`, experimental); `off` restores the central term everywhere. At such a
  node i the central lumped term (area average of (ū·∇u)_K) is replaced by the
  average of (u_i·∇u)_K weighted by A_K·max(0, −cos(u_i, x_cK − x_i)), so only
  upstream elements count; with none (inflow) advection is zero. See "Open-
  boundary upwinding" below.

- `ADCIRC_DG_FRONTNOADV=1` (**experimental**, not recommended) drops momentum
  advection in front elements, i.e. elements with a node that also belongs to
  a dry element.
- `ADCIRC_DG_LIMSKIPFRONT=1` (**experimental**): the slope limiter leaves
  front elements (elements with a node that also belongs to a dry element)
  unlimited.
- `ADCIRC_DG_LIMNOFLAT=tol` (default 0.1; `tol <= 0` turns it off). In front
  elements (a vertex belongs to both wet and dry elements, from the current
  `NOFF`), if limiting would cut the max vertex deviation below `tol` times the
  unlimited one, the element keeps its unlimited slope.
  `ADCIRC_DG_LIMNOFLAT_KEEP=0` instead keeps `tol` times the unlimited slope (a
  floor); this was tested and does not fix the spikes.
- `ADCIRC_DG_LIMWETONLY=1` (**experimental**, not recommended): the limiter's
  vertex bounds use only wet neighbour elements.
- `ADCIRC_DG_LIMITER=all|front|off` (**experimental**). This sets which wet
  elements the slope limiter acts on. `all` is the default. `front` limits only
  front elements (the complement of `LIMSKIPFRONT`), and the `LIMNOFLAT` floor
  still applies there. Combining `front` with `LIMSKIPFRONT=1` would limit
  nothing, so that combination is rejected at start-up. `off` skips the
  limiter, and the other limiter options then have no effect. Both `front` and
  `off` are **unstable** on the Katrina mesh, with forward Euler and with
  SSP(3,2) alike (see "Tides on the Katrina mesh").
- `ADCIRC_DG_LIMCOUNT=1` (serial only; ignored under MPI) writes
  `dg_limiter_count.txt` at the last step. For each element it gives how many
  limiter calls (one per RK stage) changed its slope, the fraction of all calls,
  and the mean of the largest vertex change. Nothing is written if the run
  aborts before the last step.
- `ADCIRC_DG_RK=stages,order` (**experimental**) uses SSP Runge–Kutta for the DG
  continuity step instead of forward Euler (1,1). Accepted pairs: (s≥2, 2),
  (3–8, 3), (5–8, 4). Anything else is rejected at start-up. The mass check
  needs NRK = 1. Caveat: every stage evaluates boundary forcing (fort.19/20,
  ocean and flux edges) at the start of the step, and only the ramp follows
  the stage time. So for forced runs the scheme is still first order in time.
- `ADCIRC_DG_TRACENODE=N` prints to stdout, every step, the advection,
  pressure and jump contributions to node N's momentum update, its velocity,
  and the depths and wet flags of its elements (lines starting with `TRACE`).

Always on: if any element's elevation modes become NaN after the positive-depth
operator, the flux update or the limiter, the run stops and reports the step,
the element and its state.

Flag conventions: linear vs. nonlinear DG continuity follows `NOLIFA`.
`NOLIFA=0` uses the still-water depth in the flux and wave speed; this needs
DP > 0 everywhere, and the run stops otherwise. `NOLICA=0` turns off momentum
advection. DG-SWEM keyed the linear switch on `NOLICAT`, which made
`NOLICA=NOLICAT=0` produce NaNs on meshes with dry land.

## Parallel runs (2026-12-06, branch `claude-dgcg-mpi`)

Every case run on 2, 3 and 4 ranks against serial (`compare_runs.py`):

| Case | Result on 2 / 3 / 4 ranks |
|---|---|
| lake_at_rest, beach, beach_fric, quarterannular | bitwise identical to serial |
| annulus | bitwise on 2 and 4; 3e-9 on 3 |
| Shinnecock | identical to the output precision (1e-11) |
| bowl | 5e-8 m in ζ on all three, same nodes: a serial-vs-padcirc difference, not a partition effect |

No wet/dry mismatches; global mass error ≤ 7e-15 everywhere. Two adcprep bugs
were fixed to get there:

- Elements whose three vertices lie in three different subdomains were computed
  independently by all three, and the copies drifted apart: on 4 ranks the global
  mass error grew to 1e-8 (quarterannular) with local residuals at round-off, and
  the solution diverged from serial starting at subdomain-boundary nodes. Now the
  lowest-numbered of the three computes the element and the other two receive it
  (`decomp.F`, STEP 9-DG-1/9-DG-3). Ghost copies added by STEP 5-DG-6 are received
  from that same rank. Why the independent copies diverged was not pinned down.
- The element ownership list in DG.18 (`PREPDG18`) left elements with two vertices
  in one subdomain and one in another unowned (182 of 12800 on the 2-rank bowl),
  and claimed three-way elements in all three. It now matches the halo exchange,
  and adcprep warns if the owned total differs from the element count. Only the
  mass check uses this list.

## Open-boundary upwinding (2026-12-06, branch `claude-dgcg-obupwind`)

With the front limiter fix in place, the frictionless beach failed at the open
boundary (node 214, x = 0) at 22.4 h. The lumped central advection term at an
open-boundary node only sees elements on the interior side, and at inflow it
extrapolates interior gradients outward. `ADCIRC_DG_ADVUPWIND` replaces it
with a one-sided upstream estimate (first order, consistent; see Diagnostics).

| Case | off | `ob` (default) | `all` |
|---|---|---|---|
| beach (frictionless) | fails at 22.4 h, node 214 | **finishes 48 h**, max \|u\| 1.84, 0 steps > 2 m/s | finishes, 0.88 |
| beach_fric | 0.34 | 0.34 (identical) | |
| Shinnecock | 2.42, 76272 steps > 2 m/s | 2.37, 50389 | 2.02, 4249 |
| bowl (no open boundary) | ζ L2 at τ 1.68e-2, max \|u\| 4.19 | bitwise identical | ζ L2 at τ 3.23e-2, max \|u\| 2.19 |
| lake_at_rest | at rest | | at rest (7.7e-17) |
| annulus (linear, no advection) | | bitwise identical | |
| quarterannular (nonlinear) | | max change 2.6 mm in ζ (0.4% of max), 0.57 mm/s in u | |

Mass is conserved to round-off in all of these. `all` damps the shoreline
velocities but roughly doubles the bowl elevation error and slows wetting
(first-order upwind diffusion), so `ob` is the useful setting and is now the
default (`ADCIRC_DG_ADVUPWIND=off` restores the central term). The upstream
direction is measured in true distances (X/Y offsets divided by the CPP scale
factors used for the gradients) but is not adjusted for periodic boundaries or
condensed nodes.

## Front velocity spikes (2026-12-06, branch `claude-dgcg-front`)

On the frictionless beach with `ADCIRC_DG_OBNOADV=1`, front nodes on the land
boundary showed velocity spikes of up to 9.7 m/s (671 steps above 2 m/s).
Tracing node 476 showed what happens:
1. In its only wet element (the other is dry), the slope limiter makes the
   surface exactly flat, so the pressure gradient is zero.
2. The dry-edge jump is skipped, so the only force left is the central
   Galerkin advection term with forward Euler.
3. At a draining node in 1–3 cm of water, that term amplifies itself
   (like −U²/600) until the node dries.

| run (2 days) | max \|u\| | steps with \|u\| > 2 m/s | notes |
|---|---|---|---|
| beach, `OBNOADV=1` | 9.7 | 671 | |
| beach, `OBNOADV=1` + `FRONTNOADV=1` | 1.3 | 0 | |
| beach, `FRONTNOADV=1` only | — | — | fails at 11.2 h at the open boundary (x=0) |
| `beach_fric` (Cd 0.0025), with or without `OBNOADV` | 0.33 | 0 | runs 2 days; no open-boundary failure either |

`FRONTNOADV` roughly doubles the bowl error once the water floods back (L2 at
τ 3.2e-2 vs 1.7e-2, and fewer wet nodes than exact), because the flooding
front really carries momentum. Bottom friction, which is applied implicitly,
removes both the front spikes and the open-boundary instability. Both appear
only in frictionless runs.

Limiter variants (frictionless beach with `OBNOADV=1`; bowl ζ L2 at 0.75τ / τ / 1.5τ / 1.88τ):

| variant | beach max \|u\|, steps > 2 m/s | lake at rest | bowl |
|---|---|---|---|
| current limiter | 9.7, 671 | at rest | 2.3e-2 / 1.7e-2 / 5.0e-2 / 2.4e-2 |
| `LIMSKIPFRONT=1` | 1.2, 0 | at rest | 3.2e-2 / 1.9e-2 / 5.3e-2 / 2.7e-2 |
| `LIMWETONLY=1` | 14.1, 634 | at rest | fails after τ/2 |

With `LIMSKIPFRONT=1`, Shinnecock (2 days, max \|u\| 2.35 m/s vs 2.54 m/s)
and `beach_fric` (0.35 vs 0.33 m/s) are essentially unchanged.

Narrower rule: front elements keep their unlimited slope only when the limiter
would nearly flatten them (`LIMNOFLAT`, now the default with tol = 0.1):

| variant | beach max \|u\|, steps > 2 m/s | lake at rest | bowl |
|---|---|---|---|
| **`LIMNOFLAT=0.1` (default)** | 1.5, 0 | at rest | 2.35e-2 / 1.68e-2 / 4.97e-2 / 2.38e-2 |
| `LIMNOFLAT=0.3` | 1.4, 0 | | 2.34e-2 / 1.70e-2 / 4.96e-2 / 2.39e-2 |
| `LIMNOFLAT=0.01` | 3.4, 60 | at rest | unchanged |
| floor (`LIMNOFLAT_KEEP=0`), tol 0.1 or 0.3 | 10–11, 610–668 | at rest | unchanged |

So the rule keeps bowl accuracy and removes the spikes, but only when the full
unlimited slope is kept. Even 30% of it does not give enough pressure
response. Shinnecock and `beach_fric` are essentially unchanged. With the
default settings, the frictionless beach now fails at the open boundary after
22.5 h instead of 11 h. A reviewer noted one risk: the elements that keep their
full slope are the ones the limiter would cut hardest, and nothing bounds
their upper-side overshoots (`positive_depth` only bounds depth from below). It
has not shown up in any test so far.

## Ocean boundary (2026-12-06, branch `claude-dgcg-oceanbc`)

Quarter annulus (`annulus`, 1 cm M2, linear) against the exact solution. M2
amplitude errors are fitted over the last cycle: ζ relative to the forcing
amplitude, u_r relative to max |U|. Each step halves dx (15240 → 1905 m):

| `ADCIRC_DG_OCEANP` | ζ rms (interior nodes) | u_r rms | u_r max |
|---|---|---|---|
| `exact` (default) | 4.3e-2, 1.2e-2, 2.7e-3, 6.5e-4 (order ≈ 2) | 4.2e-2, 1.6e-2, 5.6e-3, 2.1e-3 (≈ 1.4) | 1.2e-1 → 1.6e-2 |
| `dg` | 0.89 → 0.83, **does not converge** | 0.49 → 0.48 | 0.69 |
| `bjump` | 5.0e-2, 1.8e-2, 6.6e-3, 2.6e-3 (≈ 1.4) | 3.0e-2, 1.1e-2, 3.7e-3, 1.4e-3 (≈ 1.5) | 8.4e-2 → 4.7e-3 |

Without a boundary term (`dg`), the momentum equation sees no boundary
pressure at all. This matches the long-standing observation that DG
elevations alone give wrong momentum gradients at ocean boundaries. `bjump` is
the consistent weak imposition: it gives the best velocities and the smallest
|ζ_DG − ζ_bc|, but its elevation converges at a lower order than `exact`.

The beach's 11 h failure comes from momentum advection at the open boundary,
not from the boundary pressure:

| beach, 2 days | `exact` | `bjump` |
|---|---|---|
| default | fails at 11.0 h (node 72, x=0, 2 elements; large along-boundary velocity) | fails at 11.5 h |
| default, dt/2 | fails at 11.0 h | |
| `NOLICA=0` (no advection) | finishes; max \|u\| 1.5 m/s | finishes; 1.6 m/s |
| `ADCIRC_DG_OBNOADV=1` | finishes; max \|u\| 9.7 m/s (brief spike at a 1-of-2-wet land-boundary front node, ~33 h) | finishes; 17.9 m/s (same kind of spike) |

## Shoreline fixes (2026-12-06, branch `claude-dgcg-shoreline`)

Two changes on this branch. First, the lumped momentum areas `TotalArea` and `MJU` are recomputed every step
from `NOFF` (`momentum_area` in `dg_integration.F90`). Before this, `DG_CONT`
bypassed `computeWettingAndDrying`, so they kept their start-up values:
- A node that was dry at t=0 had `TotalArea = 0`. `Mom_Eqs_New_NC` then
  skipped the division by area, so the node's velocity update was too large
  by a factor of about the area itself. This is what killed the beach at its
  first run-up.
- A node that had since dried kept its larger start-up area. That
  artificially damped the front instability that the dry-edge jump skip cures.

Second, jump terms on edges with a dry neighbour are skipped by default (see
`ADCIRC_DG_JUMPALL` above). Subgrid runs with `DG_CONT` now abort at the first
step, because `computeWettingAndDrying` would overwrite `NOFF` and the areas.

| Case | Before the area fix | Area fix + `JUMPALL=1` | **Current default** (area fix + dry-edge jump skip) |
|---|---|---|---|
| quarterannular | runs; mass error ~1e-16 | (not run) | runs; mass error ~1e-15 |
| lake_at_rest | **unstable**: \|u\| grows exponentially from round-off at island shoreline nodes (3e-13 → 4e-10 → 2e-6 m/s at t = 20, 40, 60 min) | identical (no wetting or drying) | at rest to round-off: max \|u\| 2e-17 m/s, max \|ζ\| 2e-19 m |
| bowl (dx=100) | runs 2 periods; ζ L2 at τ 2.1e-2, at 1.5τ 7.1e-2 | **fails** at 0.99τ: \|u\| grows ~7 %/step at a front node with 2 of 4 elements wet | runs 2 periods; ζ L2 at τ 1.7e-2, at 1.5τ 5.0e-2; wet region closer to exact while wetting |
| beach | **fails** at the first run-up (t≈2450 s): a newly wet node with `TotalArea = 0` jumps to 23 m/s | **fails** at t≈28000 s (7.8 h), at a partially wet front node | **fails** at t≈39800 s (11 h), at open-boundary node 72 (x=0) between two wet elements, ζ≈3.4 m against a 1 m tide |
| shinnecock (dt=0.5 s) | **fails** at t≈3750 s (≈1 h), ≈43 m/s at a wet/dry edge; with JUMPSKIP at t≈24300 s (6.8 h) | (not run) | **finishes** the full 2 days; max \|u\| at the end 0.78 m/s; mass error ≲1.3e-14 |

In every run, including the ones that blew up, local and global mass balance
held to round-off up to the abort: max |r_K|/A_K ≲ 2e-15 m and relative global
error ≲ 2e-14.

Bowl ζ L2 error (before the area fix, default mode) at selected times:

| dx (m) | t = τ/8 | τ/4 | τ/2 | 3τ/4 | τ |
|---|---|---|---|---|---|
| 200 | 1.4e-2 | 1.8e-2 | 3.9e-2 | 4.7e-2 | 4.0e-2 |
| 100 | 5.6e-3 | 5.4e-3 | 1.5e-2 | 2.9e-2 | 2.1e-2 |
| 50  | 2.0e-3 | 2.4e-3 | 6.9e-3 | 2.4e-2 | 1.8e-2 |

The rate is about 1.2–1.5 up to τ/2, where the water drains toward the centre.
It falls to about 0.2 from 100→50 m once the shoreline moves back out (3τ/4, τ).
During that phase the numerical wet region lags the exact one (e.g. 8457 vs
9540 wet nodes at 3τ/4, dx=50).
