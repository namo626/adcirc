# DG-CG vs GWCE serial timing

```bash
python3 tests/dgcg/gen_cases.py && python3 tests/dgcg/gen_cases.py bowl --dx 50
CORES="7 8 10 11" tests/dgcg/perf/batch.sh      # results in tests/dgcg/runs/perf/results.tsv
```

`prep.py` copies a case and sets `IM` (4 = DG-CG, 0 = GWCE), `DT` and `RNDAY`.
Every run uses the DG time step, and GWCE also runs at 2× and 4× it (3 s for
shinnecock, the testsuite value). Runs are serial, pinned with `taskset`, and
have no mass check.

`results.tsv` is the 2026-12-10 run at commit 76cb782: gfortran, RelWithDebInfo
(`-O2 -march=nocona`), Xeon E5-2670 v3. The machine had 16 other `padcirc`
processes running at the time, so the first repeat is noisy; use the minimum.
GWCE uses ITITER=1 (JCG).

| case | NE | steps | DG ms/step | GWCE ms/step | DG/GWCE | GWCE at larger dt |
|---|---|---|---|---|---|---|
| beach_fric | 840 | 11049 | 0.53 | 0.61 | 0.88 | 4×dt: 1.66 s vs DG 5.91 s |
| shinnecock (3 h) | 5780 | 21600 | 5.03 | 3.69 | 1.36 | dt=3 s: 13.4 s vs DG 108.8 s |
| lake_at_rest | 6400 | 2256 | 4.19 | 3.28* | 1.28* | 4×dt: 1.92 s vs DG 9.46 s |
| bowl | 12800 | 1773 | 7.19 | blows up | – | blows up at 2× and 4× |
| bowl_dx50 | 51200 | 3546 | 29.6 | blows up | – | blows up at 2× and 4× |

\* On lake_at_rest the GWCE solver does 0 JCG iterations because nothing moves,
so this case understates GWCE's per-step cost.

The DG column above uses each case's fort.15 dt. Forward Euler is stable at
larger steps: 1.5 s on shinnecock (3× the 0.5 s in fort.15), 3 s on bowl,
5.9 s on beach_fric (see below).

## SSP Runge-Kutta for the DG continuity step (experiment)

Two env vars, both off by default (forward Euler is bitwise unchanged):

- `ADCIRC_DG_RK="s,o"` picks the SSP scheme from `RK_TIME` (`PREP_DG`, `dg.F90`).
  Accepted: `1,1`, `s,2` for s ≥ 2 (2–5 DG-optimized tables, s ≥ 6 the generic
  SSP(s,2)), `s,3` for 3 ≤ s ≤ 8, `s,4` for 5 ≤ s ≤ 8; anything else stops
  with an error. Boundary forcing is evaluated at each stage's time
  t^n + DTVD(irk)·dt. Velocity is frozen at u^n over the stages, so the
  coupled scheme is still first order in time; the stages only enlarge the DG
  stability/positivity limit.
- `ADCIRC_DG_STAGECHECK=1` turns off the per-edge mass-violation abort in
  `INTERNAL_EDGE_HYDRO` and instead aborts if any element's mean depth is
  ≤ 0 after a stage update (`stage_mean_depth_check`). The per-edge check
  compares one edge's flux over the whole step with the element mass: too
  strict for multi-stage schemes (each SSP(s,2) stage is a substep of
  dt/(s−1)) and a heuristic even for Euler. The mean-depth check is the exact
  condition positive_depth needs, for any scheme, so it also lets Euler go
  further.
- Known, pre-existing: with a fort.19 elevation boundary (NBFR=0),
  `computeOceanPressure` uses ETRATIO/RAMPDG from the last DG stage, i.e. t^n
  for Euler instead of t^{n+1}; with RK the lag becomes DTVD(NRK)·dt. No test
  case here uses fort.19.

Scripts: `rk_search.sh`, `rk2.sh`–`rk4.sh` (first pass, before the review
fixes; tables `rk_results.tsv`, `rk_stagecheck_results.tsv`), `rk5.sh` and
`rk6.sh` (after the fixes; `rk5_results.tsv`, `rk6_results.tsv`; labels
ending in `_sc` used the stage check). `rk_accuracy.py PERF_OUT` adds
accuracy: bowl against Thacker; shinnecock and beach_fric against Euler at
the base dt (difference at the last common output time). All runs serial,
2026-12-10/11, idle machine, one run each.

Largest dt that finished with sane results, and wall time (after the fixes;
the default-check columns are from the first pass, which differs only in
boundary forcing time):

| case (span) | Euler, default check | Euler, stage check | best SSP, stage check | GWCE |
|---|---|---|---|---|
| shinnecock (0.5 d) | 1.5 s: 165 s | 2 s: 118 s | (6,2) 8 s: 102 s; (5,3) 5 s: 118 s | 3 s: 57 s; 12 s: 14 s |
| bowl (1 period) | 3 s: 9.5 s | 5 s: 6.0 s | (4,2) 12 s: 5.9 s; (8,2) 20 s: 6.2 s | unstable |
| beach_fric (0.5 d) | 5.9 s: 4.1 s | 5.9 s: 4.4 s | (6,2) 23.5 s: 3.8 s; (4,2) 15.6 s: 3.9 s | 15.6 s: 1.7 s |

- One s-stage step costs about 1 + 0.45(s−1) Euler steps (shinnecock), so
  about 55% of an Euler step (momentum, projection, output, wet/dry
  bookkeeping) is paid once per step. Even if dt grew in proportion to s, RK
  could be at most ~2.2× faster than Euler at its limit. Against Euler with
  the stage check, the measured gain is 1.0–1.2×.
- shinnecock at dt ≥ 10 s still finishes with SSP(8,2) but is wrong
  (max |Δζ| ≈ 1 m against the reference). All other failures are
  negative-mean-depth aborts at wet/dry front elements (shinnecock 4988/5084,
  beach_fric 424/147, bowl 9042).
- bowl's error against the exact solution (output every 240 s, `rk6.sh`) is
  4.2–4.9e-2 m at every dt and scheme: spatial error dominates.

## DG timers and the interior-edge kernel

`ADCIRC_DG_TIMERS=1` prints wall time per DG section at the last step (rank 0).
`time_bins.sh TAG BIN...` runs bowl_dx50 (51200 elements, 864 steps, dt 1 s)
and shinnecock (5780 elements, 2401 steps, dt 1.5 s) with each binary, three
repeats, all binaries of a repeat at the same time on separate cores.

Shinnecock, forward Euler, before the change (share of the DG step):
interior edges 40%, post-step (jump term, nodal output, momentum areas) 26%,
slope limiter 18%, area integrals 7%, positive depth 3%. bowl_dx50: interior
edges 27%, slope limiter 27%, post-step 22%, positive depth 10%.

`INTERNAL_EDGE_HYDRO` now (1) lists the edges with a wet neighbour, (2)
computes the LLF fluxes for them with the p = 1 Gauss-point and mode loops
unrolled and `llf_flux` inlined, (3) runs the original scalar wet/dry rules and
`RHS_ZE` scatter in the original order. Results are bitwise identical to the
one-pass loop (checked in both builds below; MPI vs serial unchanged).

Interior-edge time (s), median of 3 (`edge_results.tsv`, 2026-12-11):

| build | case | before | after |
|---|---|---|---|
| default (`-O2 -march=nocona`) | bowl_dx50 | 5.26 | 3.57 (−32%) |
| default | shinnecock | 3.61 | 2.42 (−33%) |
| `-march=native -fopenmp-simd -ffp-contract=off`, loop `!$omp simd` (AVX2) | bowl_dx50 | 5.06 | 3.86 |
| same | shinnecock | 3.43 | 2.63 |

The whole DG step is 8–14% faster and the run 5–9%. GCC vectorizes the
flux loop with AVX2 once it is straight-line code (no inner loops, no
conditional loads: a short-circuit `.or.` or a `merge` of an array element
blocks if-conversion), but the vector version is ~8% slower than the scalar
one: the per-element gathers dominate. So the loop carries no simd directive.
The same SIMD build changes velocities elsewhere in the last printed digit
(1e-13, non-DG code), so cross-build comparisons are not bitwise.

## Slope limiter

`SLOPELIMITER` now (1) gets the node bounds (min/max of the element means
around each node) and the front-node flags from one element loop that scatters
to the three vertices, instead of a node loop gathering over `ELETAB`; (2)
keeps its work arrays between calls and exchanges them in one `UPDATER` call;
(3) runs the blocked vertex-limiting loop over a list of the wet elements
only, with a block size of 16 instead of 8. Results are bitwise identical to the
previous code (`bitwise.sh`: 8 cases, both builds, `ADCIRC_DG_LIMSKIPFRONT`,
`LIMWETONLY`+`LIMNOFLAT_KEEP=0`, `LIMNOFLAT=-1`, `ADCIRC_DG_RK=3,2`); 4-rank
runs of bowl and a short shinnecock give byte-identical output to before.

Limiter time and DG step (s), median of 3 (`lim_results.tsv`, 2026-12-11,
default build; the SIMD build is the same within noise):

| case | limiter before | after | DG step before | after | run before | after |
|---|---|---|---|---|---|---|
| bowl_dx50 (mostly dry) | 5.33 | 2.03 (−62%) | 17.6 | 14.6 (−17%) | 27.3 | 24.3 (−11%) |
| shinnecock (mostly wet) | 1.66 | 1.61 | 7.90 | 7.89 | 13.6 | 13.6 |

What was tried:

- The node-bound rewrite alone: −7% of limiter time on bowl_dx50, none on
  shinnecock. The win is skipping dry elements, which the old block loop
  processed (on stale block data) and then discarded.
- A plain per-element loop over the wet elements (no blocks): as fast on bowl
  but 35% *slower* on shinnecock, with or without branch-free `merge`s. Each
  element's limiting is a serial chain (3 passes × 3 vertices, each with a
  divide), so a scalar loop is latency-bound; the block loop interleaves
  independent elements. Block size 4: +6%, 16: −5% against 8.
- `-march=native -fopenmp-simd` does not speed it up.
- `bitwise.sh BIN_A BIN_B` runs 8 shortened cases (wet/dry, rain, annulus)
  with two serial binaries and `cmp`s fort.61/63/64.

## End of step (post_step)

`ADCIRC_DG_TIMERS=1` now also prints four parts of post_step after the total:
`post_jump` (`jump_EDGE_HYDRO`), `post_wres` (`WRITE_RESULTS` + nodal
exchange), `post_m2n_ob` (`modal_to_nodal`, `computeOceanPressure`),
`post_marea` (`momentum_area`). The rest of post_step is the stage-array copy
and zeroing.

The pressure-jump term was two thirds of post_step. Per interior edge it
rebuilt the two edge nodes' CG hat functions every step (`findloc`,
`dg_basis`, evaluation at the Gauss points). These depend only on the mesh, so
phi·NX and phi·NY at each Gauss point are now saved on the first call.
Bitwise identical (`bitwise.sh`, both builds, also `ADCIRC_DG_JUMPALL=1`;
4-rank bowl and short shinnecock output byte-identical).

Seconds, median of 3 (`post_results.tsv`, default build, 2026-12-11):

| case | jump before | after | post_step before | after | DG step before | after | run before | after |
|---|---|---|---|---|---|---|---|---|
| bowl_dx50 | 2.05 | 1.13 (−45%) | 3.90 | 2.92 | 13.3 | 12.3 (−7%) | 22.3 | 21.4 |
| shinnecock | 1.55 | 0.66 (−57%) | 2.29 | 1.37 | 7.37 | 6.48 (−12%) | 12.7 | 11.8 (−7%) |

The other parts are single loops over elements or nodes, about 3% of the
DG step each; they were left alone.

## Interior edges: other strategies for the gathers

Temporary timers inside `INTERNAL_EDGE_HYDRO` (not committed) split it as
list build 2–5%, pass 1 (fluxes) ~63%, pass 2 (wet/dry rules, scatter) ~34%.
Pass 1 is ~150–200 cycles per edge. GCC already pairs the six square roots
per edge into `sqrtpd` and SLP-vectorizes part of the flux arithmetic.

Median of 3, seconds (default build; `e*` binaries, not kept):

| experiment | bitwise | bowl_dx50 edges | shinnecock edges | kept |
|---|---|---|---|---|
| static edge data in edge order (`eix`, `edr`: elements, local edges, nodes, normal, BATHED, SFACED, XLEN, XLEN/AREAS) | yes | 3.34 → 3.18 (−5%) | 2.30 → 2.18 (−5%) | yes |
| + per-gp static flux factors (NY²+(NX·SFAC)², NLEQ+LEQ·HB) | yes | pass 1 −3%, pass 2 +32%: net +11% | pass 1 −4%, pass 2 +7%: net 0 | no |
| fuse pass 1 and pass 2 | yes | −1% | −2% | no |

The test meshes fit in cache (shinnecock's DG arrays ~1.3 MB, bowl_dx50's
~11 MB, L3 30 MB), so gathers mostly hit L2/L3 and the loop is bound by
instructions, not memory. Element order is what matters beyond that.
`reorder_mesh.py SRC DST random|morton|hilbert` renumbers a case's elements
(not bitwise: summation order changes):

| bowl_dx50 order | edges | pass 1 | pass 2 | slope limiter | DG step |
|---|---|---|---|---|---|
| original (structured rows) | 3.31 | 1.92 | 1.21 | 1.98 | 12.7 |
| Hilbert curve of centroids | 3.61 | 1.94 | 1.51 | 2.64 | 13.6 |
| random | 7.60 | 3.67 | 3.52 | 3.59 | 23.6 |

Shinnecock (5780 elements): random order costs 1.36× on edges, 1.18× on the
DG step. `locality.py fort.14...` measures the numbering: median element
index distance across interior edges is 2 (bowl_dx50), 1 (shinnecock) and
105 for a 5466-element subdomain of the 30 m production mesh (PE0777), with a
median node-index spread per element of 4721 (71 for shinnecock). At that
subdomain size data still fits in L2/L3, so reordering would gain perhaps
10–20% of edge time; for larger subdomains (fewer ranks) it is worth up to 2×.
Reordering elements (and nodes) per subdomain in adcprep, or the global
mesh before decomposition, is the remaining lever; it changes round-off.

## Cheaper interior-edge fluxes (experiment)

`ADCIRC_DG_FLUX=llf|llf_elem|upwind` (default `llf`, bitwise unchanged) picks
the dissipation speed a in F̂ = F_avg·n − ½a[ζ] on interior edges (p = 1 path;
boundary edges keep LLF). `llf`: max of |u·n ± c| over both states at each
Gauss point (2 sqrt per point). `llf_elem`: |u·n| + s_e·max(c_K) with c_K from
each element's largest vertex depth, once per stage (an upper bound of llf's
a). `upwind`: a = |u·n|, the exact upwind flux for the continuity equation with
the continuous CG velocity (central in linear runs). Roe (`fluxtype = 1`)
costs more than LLF. `flux_cmp.sh` runs the cases with all three (mass check
and timers on); `flux_summary.py` makes `flux_results.txt` (`flux_results.tsv`:
raw rows, including the shinnecock dt probes).

| case | measure | llf | llf_elem | upwind |
|---|---|---|---|---|
| bowl_dx50 (0.01 d) | edges / DG step (s) | 3.94 / 14.3 | 3.71 / 14.0 | 3.29 / 13.6 |
| shinnecock (0.5 d, dt 1.5) | edges / DG step (s) | 32.4 / 87.0 | 28.2 / 83.0 | 26.7 / 83.5 |
| shinnecock | difference from llf at 12 h, max / rms (m) | – | 0.063 / 0.006 | 0.45 / 0.027 |
| shinnecock | 99th pct. element spread of nodal ζ (m) | 0.026 | 0.021 | 0.20 |
| shinnecock | largest dt tried that runs | 1.8 | 1.6 (aborts at 1.8) | 2 (but rough) |
| bowl (dt 2) | worst L2 against Thacker (m) | 4.61e-2 | 4.69e-2 | 4.41e-2 |
| annulus | M2 ζ error rms / max (relative) | 0.043 / 0.085 | 0.043 / 0.085 | 0.105 / 0.271 |
| beach_fric | difference from llf at 12 h, max (m) | – | 5.9e-4 | 7.4e-3 |
| lake_at_rest | max abs ζ and u | ~1e-18 | ~1e-18 | 0 |

Mass residuals stay at round-off for all three; rain_basin and
rain_plane_stop are unchanged. Conclusions: the flux is not a big lever. Even
dropping the wave speed entirely (upwind) saves 16–28% of edge time and
4–17% of the DG step, and upwind loses the gravity-wave penalty on [ζ]:
grid-scale noise on shinnecock and 2.4× the annulus M2 error. `llf_elem`
keeps llf's accuracy but saves only 1–5% of the DG step, and its
overestimated speed on steep bathymetry lowers the stable dt (shinnecock
1.8 → 1.6 s), which costs more than it saves. LLF stays the default.
