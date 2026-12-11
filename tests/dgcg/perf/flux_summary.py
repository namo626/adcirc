#!/usr/bin/env python3
"""flux_summary.py PERF_OUT: one row per flux_cmp.sh run.

Columns: case, run label, status, wall (s), interior-edge and DG-step time from
the DG timers, mass check (max |global err|/V0 and max |r_K|/A_K), and an
accuracy measure:
  bowl          worst L2(zeta) against Thacker over the output records
  lake_at_rest  max |zeta| at initially wet nodes and max |u|
  annulus       rms / max M2 zeta error relative to the boundary amplitude
  rain_basin    max |dV - rain| / rain
  rain_plane_*  worst relative L2 of h against the kinematic wave
  others        max / rms |zeta - zeta_llf| at the last common output time over
                nodes wet in both, and the number of nodes whose wet/dry differs
"""
import contextlib
import io
import math
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, ".."))
import analyze  # noqa: E402
import gen_cases  # noqa: E402

DRY = -99999.0
out = sys.argv[1]


def timers(run):
    t = {}
    try:
        txt = open(os.path.join(run, "log.txt"), errors="replace").read()
    except OSError:
        return t
    for k, v in re.findall(r"^\s+(int_edges|DG total)\s+([\d.]+)", txt, re.M):
        t[k] = float(v)
    return t


def mass(run):
    p = os.path.join(run, "dg_mass_balance.txt")
    if not os.path.exists(p):
        return "", ""
    rows = [l.split() for l in open(p) if not l.startswith("#")]
    if not rows:
        return "", ""
    return (f"{max(abs(float(r[6])) for r in rows):.1e}",
            f"{max(float(r[7]) for r in rows):.1e}")


def records(run):
    return {round(t, 3): [v[0] for v in vals]
            for t, _, vals in analyze.read_ascii_global(os.path.join(run, "fort.63"), 1)}


def quiet(f, *a):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        f(*a)
    return buf.getvalue()


def accuracy(case, run, label):
    _, x, y, dp = analyze.read_fort14(os.path.join(run, "fort.14"))
    h0 = analyze.h0_from_fort15(run)
    if case == "bowl":
        worst = 0.0
        for t, _, vals in analyze.read_ascii_global(os.path.join(run, "fort.63"), 1):
            se = n = 0
            for xi, yi, d, (z,) in zip(x, y, dp, vals):
                H, _, _ = gen_cases.bowl_exact(xi, yi, t)
                if H > h0 and z != DRY:
                    se += (z - (H - d)) ** 2
                    n += 1
            if n:
                worst = max(worst, math.sqrt(se / n))
        return f"L2 {worst:.3e}"
    if case == "lake_at_rest":
        s = quiet(analyze.analyze_lake, run, x, y, dp, h0)
        z = re.search(r"zeta\| \(wet nodes\)\s+(\S+)", s).group(1)
        u = re.search(r"max \|u\|\s+(\S+)", s).group(1)
        return f"|z| {z}  |u| {u}"
    if case == "annulus":
        s = quiet(analyze.analyze_annulus, run, x, y, dp, h0)
        m = re.search(r"zeta \(interior nodes\)\s+rms (\S+)\s+max (\S+)", s)
        return f"M2 zeta rms {m.group(1)} max {m.group(2)}"
    if case == "rain_basin":
        s = quiet(analyze.analyze_rain_basin, run)
        return "dV/rain " + re.search(r"max \|dV - rain\|/rain\s+(\S+)", s).group(1)
    if case.startswith("rain_plane"):
        s = quiet(analyze.analyze_rain_plane, run, x, y, dp, h0)
        rel = [float(l.split()[3]) for l in s.splitlines()
               if re.match(r"\s+\d+\.\d+\s+\S+\s+\S+\s+\d", l)]
        return f"relL2(h) max {max(rel):.3f} end {rel[-1]:.3f}"
    flux = label.split("_dt")[0]
    ref = os.path.join(out, f"{case}_{label.replace(flux + '_', 'llf_', 1)}")
    if flux == "llf" or not os.path.exists(os.path.join(ref, "fort.63")):
        return ""
    a, b = records(ref), records(run)
    common = sorted(set(a) & set(b))
    if not common:
        return ""
    t = common[-1]
    d = [abs(p - q) for p, q in zip(a[t], b[t]) if p != DRY and q != DRY]
    nwd = sum((p == DRY) != (q == DRY) for p, q in zip(a[t], b[t]))
    return (f"vs llf t={t / 3600:.1f}h max {max(d):.2e} rms "
            f"{math.sqrt(sum(v * v for v in d) / len(d)):.2e} wd {nwd}")


rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(out, "results.tsv"))]
print(f"{'case':16s} {'run':22s} {'status':12s} {'wall':>7s} {'edges':>6s} {'DG':>7s} "
      f"{'glob':>8s} {'r_K':>8s}  accuracy")
for label, case, im, dt, rnday, nsteps, wall, ec, note, rk in sorted(
        rows, key=lambda r: (r[1], float(r[3]), r[0])):
    run = os.path.join(out, f"{case}_{label}")
    ok = ec == "0" and note.startswith("ok")
    t = timers(run)
    g, r = mass(run)
    acc = ""
    if ok and case != "bowl_dx50":
        try:
            acc = accuracy(case, run, label)
        except Exception as e:  # keep the table going
            acc = f"(accuracy failed: {e})"
    st = "ok" if ok else (note[:12] if note else f"exit {ec}")
    print(f"{case:16s} {label:22s} {st:12s} {float(wall):7.1f} {t.get('int_edges', 0):6.2f} "
          f"{t.get('DG total', 0):7.2f} {g:>8s} {r:>8s}  {acc}")
