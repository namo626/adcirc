#!/usr/bin/env python3
"""Accuracy of the rk_search.sh runs.

    python3 rk_accuracy.py PERF_OUT

bowl: L2 error of zeta against Thacker's solution at wet nodes, worst over the
output records (analyze.py's measure). shinnecock and beach_fric: difference
from the forward Euler run at the base dt (run directory CASE_rk11_x1; symlink
it if the reference has another label) at the final common
output time, over nodes wet in both runs (max and RMS of zeta), plus the number
of nodes whose wet/dry status differs. Prints one row per finished run, with
wall time from results.tsv.
"""
import math
import os
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, ".."))
import analyze  # noqa: E402
import gen_cases  # noqa: E402

DRY = -99999.0
out = sys.argv[1]


def records(run):
    return {round(t, 3): [v[0] for v in vals]
            for t, _, vals in analyze.read_ascii_global(os.path.join(run, "fort.63"), 1)}


def bowl_err(run, x, y, dp, h0):
    worst = 0.0
    for t, _, vals in analyze.read_ascii_global(os.path.join(run, "fort.63"), 1):
        se, n = 0.0, 0
        for xi, yi, d, (z,) in zip(x, y, dp, vals):
            H, _, _ = gen_cases.bowl_exact(xi, yi, t)
            if H > h0 and z != DRY:
                se += (z - (H - d)) ** 2
                n += 1
        if n:
            worst = max(worst, math.sqrt(se / n))
    return worst


rows = [line.rstrip("\n").split("\t") for line in open(os.path.join(out, "results.tsv"))]
refs = {}
print(f"{'case':12s} {'rk':4s} {'dt':>7s} {'wall_s':>8s} {'status':14s} {'err':>10s} {'rms':>10s} {'n_wd_diff':>9s}  label")
for label, case, im, dt, rnday, nsteps, wall, ec, note, rk in sorted(
        rows, key=lambda r: (r[1], r[9], float(r[3]))):
    run = os.path.join(out, f"{case}_{label}")
    ok = ec == "0" and note.startswith("ok")
    err = rms = nwd = ""
    if ok:
        _, x, y, dp = analyze.read_fort14(os.path.join(run, "fort.14"))
        if case == "bowl":
            err = f"{bowl_err(run, x, y, dp, analyze.h0_from_fort15(run)):10.3e}"
        else:
            if case not in refs:
                refs[case] = records(os.path.join(out, f"{case}_rk11_x1"))
            ref = refs[case]
            rec = records(run)
            common = sorted(set(ref) & set(rec))
            if common:
                t = common[-1]
                a, b = ref[t], rec[t]
                d = [abs(p - q) for p, q in zip(a, b) if p != DRY and q != DRY]
                nwd = str(sum((p == DRY) != (q == DRY) for p, q in zip(a, b)))
                err = f"{max(d):10.3e}"
                rms = f"{math.sqrt(sum(v * v for v in d) / len(d)):10.3e}"
    status = "ok" if ok else (note[:14] if note else f"exit {ec}")
    print(f"{case:12s} {rk:4s} {float(dt):7.3f} {float(wall):8.2f} {status:14s} {err:>10s} {rms:>10s} {nwd:>9s}  {label}")
