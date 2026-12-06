# DG-CG test cases

Small serial cases for the DG-continuity / CG-momentum scheme (`IM=4`). They
focus on wetting/drying and local mass balance. Matching GWCE results is not a
goal here.

## Quick start

```bash
cmake --build build                      # from the repo root
python3 tests/dgcg/gen_cases.py          # writes cases/{lake_at_rest,bowl,beach}
tests/dgcg/run_case.sh lake_at_rest      # runs in tests/dgcg/runs/lake_at_rest
ADCIRC_DG_JUMPALL=1 tests/dgcg/run_case.sh lake_at_rest    # old jump-term behaviour, see below
python3 tests/dgcg/analyze.py tests/dgcg/runs/bowl          # re-analyze a run
```

`gen_cases.py CASE --dx DX` writes a different resolution to `cases/CASE_dxDX`
(used for the bowl convergence runs). Generated cases and `runs/` are
git-ignored. `quarterannular` and `shinnecock` are committed because they come
from [adcirc-testsuite](https://github.com/adcirc/adcirc-testsuite).

## Cases

| Case | Source | Tests | Friction |
|---|---|---|---|
| `quarterannular` | testsuite `adcirc_quarterannular-2d`, `IM` 0→4 | fully wet baseline, tidal elevation boundary | linear 0.0025 (as in the suite) |
| `lake_at_rest` | generated (Bunya et al. 2009 §4.1) | well-balancing at wet/dry fronts: closed basin, ζ=0, emerged Gaussian island and dry beach. Exact solution: u=0, ζ=0 | none |
| `bowl` | generated (Bunya et al. 2009 §4.5, Thacker) | moving shoreline with an analytical solution; convergence in dx | none |
| `beach` | generated | tide running up a planar 1:2000 beach from an elevation boundary; mass balance with boundary fluxes | none |
| `shinnecock` | testsuite `adcirc_shinnecock_inlet` | real mesh with tidal flats | hybrid nonlinear (as in the suite) |

Changes to `shinnecock` relative to the suite: `IM=4`, `NTIP=0` and `NTIF=0`
(the DG path has no tidal potential term), `NRAMP=1` with `DRAMP=0.5`,
hot-start output off, and `DT` 3.0→0.5 s. The smallest inlet element has
h/c ≈ 2.3 s, so the suite's 3 s step is far above the explicit P1 DG limit;
it blows up within 200 s.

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
  works only for serial runs with `NRK=1` and no rain.
  - Local residual per element:
    `r_K = A_K (ζ̄_K^{n+1} − ζ̄_K^n) + Δt Σ_{e∈∂K} ±Φ_e`.
    Here `Φ_e = ∫_e F̂·n ds` is computed once per edge from the same `F̂` the
    solver uses, so `r_K = 0` means each element's mass change equals its
    single-valued edge fluxes. Any change to mode 1 from the positive-depth
    operator or the limiter shows up here.
  - Global: `V(t) − V(0) − ∫ (net boundary inflow) dt`.
  - Columns: `it time V dV cum_inflow global_err rel_global_err max|r_K|/A_K sum|r_K| n_wet`.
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

## Status (2026-12-06, branch `claude-dgcg-shoreline`)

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
