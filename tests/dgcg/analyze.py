#!/usr/bin/env python3
"""Summarize a DG-CG test run.

    python3 analyze.py RUNDIR [--case lake_at_rest|bowl|beach|seiche|quarterannular]

Always reports the mass-balance diagnostic (dg_mass_balance.txt, written when
the run used ADCIRC_DG_MASSCHECK=1) and whether ADCIRC finished. With --case
it also reports case-specific accuracy:
  lake_at_rest  max |zeta| at initially wet nodes and max |u| (should be ~0)
  bowl          L2 / max error of zeta against Thacker's solution at wet nodes
The case is guessed from the fort.14 title if --case is omitted.
"""
import argparse
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_cases  # noqa: E402

DRY = -99999.0


def read_fort14(path):
    with open(path) as f:
        title = f.readline().strip()
        ne, npn = map(int, f.readline().split()[:2])
        x, y, dp = [], [], []
        for _ in range(npn):
            p = f.readline().split()
            x.append(float(p[1]))
            y.append(float(p[2]))
            dp.append(float(p[3]))
    return title, x, y, dp


def read_ascii_global(path, ncol):
    """Yield (time, it, values) for an ASCII fort.63 (ncol=1) or fort.64 (ncol=2)."""
    with open(path) as f:
        f.readline()
        hdr = f.readline().split()
        npn = int(hdr[1])
        while True:
            line = f.readline()
            if not line.strip():
                return
            t, it = line.split()[:2]
            vals = []
            for _ in range(npn):
                p = f.readline().split()
                vals.append(tuple(float(v) for v in p[1:1 + ncol]))
            yield float(t), int(it), vals


def mass_summary(run):
    path = os.path.join(run, "dg_mass_balance.txt")
    if not os.path.exists(path):
        print("  mass balance: no dg_mass_balance.txt (run with ADCIRC_DG_MASSCHECK=1)")
        return
    rows = [l.split() for l in open(path) if not l.startswith("#")]
    if not rows:
        print("  mass balance: empty")
        return
    g = max(abs(float(r[6])) for r in rows)
    loc = max(float(r[7]) for r in rows)
    last = rows[-1]
    print(f"  steps completed        {last[0]}  (t = {float(last[1]):.1f} s)")
    print(f"  max |global err|/V0    {g:.3e}")
    print(f"  max |r_K|/A_K  (m)     {loc:.3e}")
    print(f"  wet elements at end    {last[9]}")


def finished(run):
    for name in ("log.txt", "fort.16"):
        p = os.path.join(run, name)
        if os.path.exists(p) and "terminating normally" in open(p, errors="replace").read():
            return True
    return False


def analyze_lake(run, x, y, dp, h0):
    wet0 = [d > h0 for d in dp]
    zmax, umax = 0.0, 0.0
    for _, _, vals in read_ascii_global(os.path.join(run, "fort.63"), 1):
        for w, (z,) in zip(wet0, vals):
            if w and z != DRY:
                zmax = max(zmax, abs(z))
    for _, _, vals in read_ascii_global(os.path.join(run, "fort.64"), 2):
        for u, v in vals:
            umax = max(umax, math.hypot(u, v))
    print(f"  max |zeta| (wet nodes) {zmax:.3e} m")
    print(f"  max |u|                {umax:.3e} m/s")


def analyze_bowl(run, x, y, dp, h0):
    tau = gen_cases.BOWL_PERIOD
    print(f"  {'t/tau':>6s} {'L2(zeta)':>10s} {'max|err|':>10s} {'n_wet':>6s} {'n_exact_wet':>11s}")
    for t, _, vals in read_ascii_global(os.path.join(run, "fort.63"), 1):
        se, emax, n, nex = 0.0, 0.0, 0, 0
        for xi, yi, d, (z,) in zip(x, y, dp, vals):
            H, _, _ = gen_cases.bowl_exact(xi, yi, t)
            if H > h0:
                nex += 1
                if z != DRY:
                    e = z - (H - d)
                    se += e * e
                    emax = max(emax, abs(e))
                    n += 1
        l2 = math.sqrt(se / n) if n else float("nan")
        print(f"  {t / tau:6.3f} {l2:10.3e} {emax:10.3e} {n:6d} {nex:11d}")


def h0_from_fort15(run):
    for line in open(os.path.join(run, "fort.15")):
        if "H0" in line.split("!")[-1]:
            return float(line.split()[0])
    return 0.01


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("--case")
    a = ap.parse_args()
    title, x, y, dp = read_fort14(os.path.join(a.run, "fort.14"))
    case = a.case or next((c for c in ("lake_at_rest", "parabolic_bowl", "sloping_beach")
                           if title.startswith(c)), None)
    print(f"{a.run}: {title}")
    print(f"  finished normally      {finished(a.run)}")
    mass_summary(a.run)
    h0 = h0_from_fort15(a.run)
    if case == "lake_at_rest":
        analyze_lake(a.run, x, y, dp, h0)
    elif case in ("bowl", "parabolic_bowl"):
        analyze_bowl(a.run, x, y, dp, h0)


if __name__ == "__main__":
    main()
