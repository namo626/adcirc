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

- `ADCIRC_DG_RK="s,o"` picks the SSP scheme from `RK_TIME` (`PREP_DG`, `dg.F90`):
  `2,2`–`5,2` (DG-optimized; s≥6 with o=2 falls back to the generic SSP(s,2)),
  `3,3`–`8,3`, `5,4`–`7,4`. Velocity is frozen at u^n over the stages and
  boundary forcing is evaluated at t^n, so the coupled scheme is still first
  order in time; the stages only enlarge the DG stability/positivity limit.
- `ADCIRC_DG_STAGECHECK=1` scales the `INTERNAL_EDGE_HYDRO` mass-violation
  abort by the stage's forward Euler substep, `BTVD(irk,irk)/ATVD(irk,irk)*dt`,
  instead of the whole step. That ratio is 1 for Euler and SSP(3,3) but
  1/(s-1) for SSP(s,2), so the default check aborts SSP(s,2) runs too early.

`rk_search.sh` (no stage check), `rk2.sh` (shinnecock past 4 s, GWCE limit),
`rk3.sh` and `rk4.sh` (stage check, binary in `build2`) run the search.
`rk_accuracy.py PERF_OUT` adds accuracy: bowl against Thacker; shinnecock and
beach_fric against Euler at the base dt (difference at the last common output
time). Raw tables: `rk_results.tsv`, `rk_stagecheck_results.tsv` (2026-12-10,
idle machine, one run each).

Largest dt that finished with sane results, and wall time:

| case (span) | Euler | best SSP, default check | best SSP, stage check | GWCE |
|---|---|---|---|---|
| shinnecock (0.5 d) | 1.5 s: 165 s | (5,2) 6 s: 115 s | (6,2) 8 s: 102 s | 3 s: 57 s; 12 s: 14 s |
| bowl (1 period) | 3 s: 9.5 s | 3 s for every scheme | (4,2) 8 s: 8.8 s; (8,2) 12 s: 10.5 s | unstable |
| beach_fric (0.5 d) | 5.9 s: 4.1 s | (4,2) 15.6 s: 3.6 s | (6,2) 23.5 s: 3.8 s; 31.3 s: 2.9 s (error 20×) | 15.6 s: 1.7 s |

- One s-stage step costs about 1 + 0.45(s-1) Euler steps (shinnecock), so
  about 55% of an Euler step (momentum, projection, output, wet/dry
  bookkeeping) is paid once per step. Even if dt grew in proportion to s, RK
  could be at most ~2.2× faster than Euler at its limit; measured gains are
  1.0–1.6×.
- shinnecock at dt ≥ 10 s still finishes with SSP(8,2)–(12,2) but is wrong
  (max |Δζ| > 1 m against the reference). Failures are mass-violation or
  negative-depth aborts at front edges (edge 7709 early, 7638 near t = 0.3 d).
- bowl's error against the exact solution is 4.7–4.9e-2 m at every dt and
  scheme (spatial error dominates).
