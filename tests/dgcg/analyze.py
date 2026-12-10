#!/usr/bin/env python3
"""Summarize a DG-CG test run.

    python3 analyze.py RUNDIR [--case lake_at_rest|bowl|beach|seiche|quarterannular|resonant_gulf|river_channel|river_dry]

Always reports the mass-balance diagnostic (dg_mass_balance.txt, written when
the run used ADCIRC_DG_MASSCHECK=1) and whether ADCIRC finished. With --case
it also reports case-specific accuracy:
  lake_at_rest  max |zeta| at initially wet nodes and max |u| (should be ~0)
  bowl          L2 / max error of zeta against Thacker's solution at wet nodes
The case is guessed from the fort.14 title if --case is omitted.
"""
import argparse
import cmath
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


def last_cycle_harmonic(path, ncol, period):
    """Complex M2 amplitude per node and column from the last full period of
    an ASCII fort.63/64 (uniformly spaced records covering the period)."""
    recs = list(read_ascii_global(path, ncol))
    t_end = recs[-1][0]
    last = [r for r in recs if r[0] > t_end - period + 1e-6]
    w = 2.0 * math.pi / period
    n = len(last)
    npn = len(last[0][2])
    amp = [[0j] * ncol for _ in range(npn)]
    for t, _, vals in last:
        e = cmath.exp(-1j * w * t) * 2.0 / n
        for i, v in enumerate(vals):
            for c in range(ncol):
                amp[i][c] += v[c] * e
    return amp, n


def analyze_annulus(run, x, y, dp, h0):
    """M2 amplitude/phase errors against the linear Lynch & Gray solution."""
    T = gen_cases.ANN_PERIOD
    A = gen_cases.ANN_AMP
    Zh, nz = last_cycle_harmonic(os.path.join(run, "fort.63"), 1, T)
    Uh, nu = last_cycle_harmonic(os.path.join(run, "fort.64"), 2, T)
    open_r = gen_cases.ANN_R2 * (1 - 1e-9)
    ez, eu, et = [], [], []
    umax = 0.0
    for i, (xi, yi) in enumerate(zip(x, y)):
        r = math.hypot(xi, yi)
        c, s = xi / r, yi / r
        Zx, Ux = gen_cases.annulus_exact(r)
        umax = max(umax, abs(Ux))
        ur = Uh[i][0] * c + Uh[i][1] * s
        ut = -Uh[i][0] * s + Uh[i][1] * c
        if r < open_r:          # boundary-node elevations are overwritten with exact values
            ez.append(abs(Zh[i][0] - Zx) / A)
        eu.append(abs(ur - Ux))
        et.append(abs(ut))
    rms = lambda v: math.sqrt(sum(e * e for e in v) / len(v))
    print(f"  M2 fit over last cycle ({nz} samples); errors relative to amp={A} m and max|U|={umax:.3e} m/s")
    print(f"  zeta (interior nodes)  rms {rms(ez):.3e}  max {max(ez):.3e}")
    print(f"  u_r                    rms {rms(eu) / umax:.3e}  max {max(eu) / umax:.3e}")
    print(f"  u_theta (exact 0)      rms {rms(et) / umax:.3e}  max {max(et) / umax:.3e}")


def gulf_errors(run, x):
    """M2 errors of a resonant_gulf run against the exact solution (dict)."""
    T = gen_cases.GULF_PERIOD
    Zh, nz = last_cycle_harmonic(os.path.join(run, "fort.63"), 1, T)
    Uh, nu = last_cycle_harmonic(os.path.join(run, "fort.64"), 2, T)
    Z0, _ = gen_cases.gulf_exact(0.0)
    umax = max(abs(gen_cases.gulf_exact(xi)[1]) for xi in x)
    open_x = gen_cases.GULF_L * (1 - 1e-9)
    ez, eu, ev, head = [], [], [], []
    for i, xi in enumerate(x):
        Zx, Ux = gen_cases.gulf_exact(xi)
        if xi < open_x:          # boundary-node elevations are overwritten with exact values
            ez.append(abs(Zh[i][0] - Zx) / abs(Z0))
        if xi < 1e-6:
            head.append(Zh[i][0])
        eu.append(abs(Uh[i][0] - Ux))
        ev.append(abs(Uh[i][1]))
    rms = lambda v: math.sqrt(sum(e * e for e in v) / len(v))
    zh = sum(head) / len(head)
    dph = (math.degrees(cmath.phase(zh) - cmath.phase(Z0)) + 180) % 360 - 180
    return dict(nz=nz, z0=abs(Z0), umax=umax, head_ratio=abs(zh) / abs(Z0), head_phase=dph,
                z_rms=rms(ez), z_max=max(ez), u_rms=rms(eu) / umax, u_max=max(eu) / umax,
                v_rms=rms(ev) / umax, v_max=max(ev) / umax)


def analyze_gulf(run, x, y, dp, h0):
    """M2 errors against the exact near-resonant gulf solution."""
    e = gulf_errors(run, x)
    print(f"  M2 fit over last cycle ({e['nz']} samples); zeta errors relative to the exact head "
          f"amplitude {e['z0']:.4f} m, u errors to max|U|={e['umax']:.3e} m/s")
    print(f"  head amplitude ratio   {e['head_ratio']:.4f}   phase error {e['head_phase']:+.2f} deg "
          f"(model later if negative)")
    print(f"  zeta (interior nodes)  rms {e['z_rms']:.3e}  max {e['z_max']:.3e}")
    print(f"  u                      rms {e['u_rms']:.3e}  max {e['u_max']:.3e}")
    print(f"  v (exact 0)            rms {e['v_rms']:.3e}  max {e['v_max']:.3e}")


def rain_from_fort15(run):
    """(rate m/s, stop time s or None) from &dgRainControl, or (None, None)."""
    for line in open(os.path.join(run, "fort.15")):
        if line.lstrip().lower().startswith("&dgraincontrol"):
            rate, stop = 25.4 / 3.6e6, None
            for part in line.replace(",", " ").split():
                k = part.lower()
                if k.startswith("rainrate="):
                    rate = float(part.split("=")[1]) / 3.6e6
                elif k.startswith("rainstop="):
                    stop = float(part.split("=")[1])
            return rate, stop
    return None, None


def rain_rate_from_fort15(run):
    """Constant rain rate (m/s) from &dgRainControl, or None."""
    return rain_from_fort15(run)[0]


def analyze_rain_basin(run):
    """Volume gain against R A t. Uses the full-precision volume column (2),
    relative to the first row, since dV and cum_rain are printed to 6 digits."""
    rate, stop = rain_from_fort15(run)
    path = os.path.join(run, "dg_mass_balance.txt")
    if rate is None or not os.path.exists(path):
        return
    title, x, y, dp = read_fort14(os.path.join(run, "fort.14"))
    area = (max(x) - min(x)) * (max(y) - min(y))
    rows = [l.split() for l in open(path) if not l.startswith("#")]
    rained = lambda t: rate * area * (t if stop is None else min(t, stop))
    t1, v1 = float(rows[0][1]), float(rows[0][2])
    worst = max(abs(float(r[2]) - v1 - (rained(float(r[1])) - rained(t1)))
                / rained(float(r[1])) for r in rows[1:])
    t, dv = float(rows[-1][1]), float(rows[-1][3])
    print(f"  rain volume at end     {rained(t):.6e} m3  (dV = {dv:.6e})")
    print(f"  max |dV - rain|/rain   {worst:.3e}")
    if stop is not None:
        print(f"  {'t (h)':>6s} {'n_wet':>6s}")
        for r in rows[::max(1, len(rows) // 12)] + [rows[-1]]:
            print(f"  {float(r[1]) / 3600:6.2f} {int(r[9]):6d}")


def analyze_rain_plane(run, x, y, dp, h0):
    """Depth and unit discharge on the plane against the kinematic wave.
    Norms use 10 m <= x <= L-10 m: the kinematic wave has no drawdown at the
    slope break at x=L (or boundary layer at the wall), and the reservoir floods
    the ramp late in the run. q is the nodal u*H averaged over the nodes at
    the grid column nearest x = L-20 m."""
    rate, stop = rain_from_fort15(run)
    L = gen_cases.PLANE_L
    tc = gen_cases.plane_tc(rate)
    exact = ((lambda x_, t_: gen_cases.plane_exact(x_, t_, rate)) if stop is None else
             (lambda x_, t_: gen_cases.plane_exact_stop(x_, t_, rate, stop)))
    if stop is not None:
        print(f"  rain stops at t = {stop:.1f} s = {stop / tc:.2f} t_c")
    alpha = math.sqrt(gen_cases.PLANE_S0) / gen_cases.PLANE_N
    plane = [i for i, xi in enumerate(x) if 10.0 <= xi <= L - 10.0]
    xq = min(set(x), key=lambda v: abs(v - (L - 20.0)))
    col = [i for i, xi in enumerate(x) if xi == xq]
    print(f"  rain {rate * 3.6e6:g} mm/hr, t_c = {tc:.0f} s, steady h(L) = "
          f"{gen_cases.plane_exact(L, 1e9, rate) * 100:.2f} cm")
    print(f"  {'t/tc':>5s} {'L2(h)':>9s} {'max|err|':>9s} {'relL2':>7s} "
          f"{'q(x=' + format(xq, '.0f') + ')':>10s} {'q_exact':>10s} {'n_dry':>5s}")
    vel = {t: v for t, _, v in read_ascii_global(os.path.join(run, "fort.64"), 2)}
    for t, _, vals in read_ascii_global(os.path.join(run, "fort.63"), 1):
        if t <= 0:
            continue
        se = sh = emax = 0.0
        ndry = 0
        for i in plane:
            he = exact(x[i], t)
            z = vals[i][0]
            hn = h0 if z == DRY else z + dp[i]
            ndry += z == DRY
            se += (hn - he) ** 2
            sh += he * he
            emax = max(emax, abs(hn - he))
        uv = vel.get(t)
        q = float("nan")
        if uv:
            q = sum(uv[i][0] * (vals[i][0] + dp[i]) for i in col if vals[i][0] != DRY) / len(col)
        qe = alpha * exact(xq, t) ** (5.0 / 3.0)
        print(f"  {t / tc:5.2f} {math.sqrt(se / len(plane)):9.2e} {emax:9.2e} "
              f"{math.sqrt(se / sh):7.3f} {q:10.3e} {qe:10.3e} {ndry:5d}")


def analyze_river(run, x, y, dp, h0, dry):
    """Steady backwater profile and discharge for river_channel / river_dry.
    Errors use the nodes with x >= 500 m (the inlet boundary layer is
    excluded). Discharge is the mean nodal u*H over the grid column nearest
    each station; it should approach RIVER_Q once steady."""
    print(f"  {'t(h)':>5s} {'L2(zeta)':>9s} {'max|err|':>9s} {'zeta(0)':>8s} {'exact':>8s} "
          f"{'q(2km)':>7s} {'q(5km)':>7s} {'q(9km)':>7s} {'n_dry':>5s}")
    xs = sorted(set(round(v, 6) for v in x))
    advect = nolica_from_fort15(run) != 0
    exact = dict(zip(xs, gen_cases.river_steady(xs, dry, advect=advect)))
    if not advect:
        print("  NOLICA=0: exact profile without advection")
    ze = [exact[round(v, 6)] for v in x]
    cols = []
    for xq in (2000.0, 5000.0, 9000.0):
        xc = min(xs, key=lambda v: abs(v - xq))
        cols.append([i for i, xi in enumerate(x) if round(xi, 6) == xc])
    vel = {t: v for t, _, v in read_ascii_global(os.path.join(run, "fort.64"), 2)}
    for t, _, vals in read_ascii_global(os.path.join(run, "fort.63"), 1):
        if t <= 0:
            continue
        se = emax = 0.0
        n = ndry = 0
        for i, (z,) in enumerate(vals):
            if z == DRY:
                ndry += 1
                continue
            if x[i] >= 500.0:
                e = z - ze[i]
                se += e * e
                emax = max(emax, abs(e))
                n += 1
        z0 = [vals[i][0] for i, xi in enumerate(x) if xi == 0.0 and vals[i][0] != DRY]
        z0 = sum(z0) / len(z0) if z0 else float("nan")
        uv = vel.get(t)
        qs = []
        for col in cols:
            w = [uv[i][0] * (vals[i][0] + dp[i]) for i in col if vals[i][0] != DRY] if uv else []
            qs.append(sum(w) / len(w) if w else float("nan"))
        print(f"  {t / 3600:5.1f} {math.sqrt(se / max(n, 1)):9.2e} {emax:9.2e} {z0:8.4f} "
              f"{exact[0.0]:8.4f} " + " ".join(f"{q:7.3f}" for q in qs) + f" {ndry:5d}")


def nolica_from_fort15(run):
    for line in open(os.path.join(run, "fort.15")):
        if line.split("!")[-1].strip().startswith("NOLICA") and \
                not line.split("!")[-1].strip().startswith("NOLICAT"):
            return int(line.split()[0])
    return 1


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
    case = a.case or next((c for c in ("lake_at_rest", "parabolic_bowl", "sloping_beach",
                                       "quarter_annulus", "rain_basin", "rain_plane",
                                       "resonant_gulf", "river_channel", "river_dry")
                           if title.startswith(c)), None)
    print(f"{a.run}: {title}")
    print(f"  finished normally      {finished(a.run)}")
    mass_summary(a.run)
    h0 = h0_from_fort15(a.run)
    if case == "lake_at_rest":
        analyze_lake(a.run, x, y, dp, h0)
    elif case in ("bowl", "parabolic_bowl"):
        analyze_bowl(a.run, x, y, dp, h0)
    elif case in ("annulus", "quarter_annulus"):
        analyze_annulus(a.run, x, y, dp, h0)
    elif case == "resonant_gulf":
        analyze_gulf(a.run, x, y, dp, h0)
    elif case in ("rain_basin", "rain_basin_stop"):
        analyze_rain_basin(a.run)
    elif case in ("rain_plane", "rain_plane_stop"):
        analyze_rain_plane(a.run, x, y, dp, h0)
    elif case in ("river_channel", "river_dry"):
        analyze_river(a.run, x, y, dp, h0, case == "river_dry")


if __name__ == "__main__":
    main()
