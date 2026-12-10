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
