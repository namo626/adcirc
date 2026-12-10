#!/usr/bin/env python3
"""Generate the synthetic DG-CG test cases (fort.14, fort.15, fort.13).

All cases are frictionless, Cartesian (ICS=1) and use IM=4 (DG continuity).
Meshes are structured rectangles split into triangles with alternating
diagonals; interior nodes can be jittered so the mesh is not symmetric.

    python3 gen_cases.py                 # all cases at default resolution
    python3 gen_cases.py bowl --dx 200   # one case, custom resolution
    python3 gen_cases.py --list

Cases
-----
lake_at_rest   Closed basin with an emerged island and a dry beach, water at
               rest (zeta=0). Exact solution: nothing moves (Bunya et al. 2009, 4.1).
bowl           Thacker's parabolic bowl, closed basin with moving shoreline.
               Analytical solution (Bunya et al. 2009, 4.5).
beach          Tidal flow on a planar sloping beach driven by an elevation
               boundary. No exact solution; tests wetting/drying fronts and
               mass balance with boundary fluxes.
rain_basin     Constant rain (IM=5) on a closed basin that is half dry land.
               Exact: V(t) = V(0) + R A t, local residuals at round-off.
rain_plane     Constant rain on a dry tilted plane with Manning friction that
               drains into a closed reservoir. Kinematic-wave solution on the
               plane: h = min(R t, (R x / alpha)^(3/5)), alpha = sqrt(S0)/n.
rain_basin_stop, rain_plane_stop
               The same with rain stopping partway (rainStop): drainage and
               drying. The plane has a kinematic-wave recession solution.
resonant_gulf  Flat 315 km channel, closed at the head, M2 elevation at the mouth,
               linear with linear friction; 0.9 of a quarter wavelength, so the head
               amplitude is 6.1x the forcing and sensitive to numerical damping.
               Exact: Z = A cos(kx)/cos(kL).
river_channel  River inflow (2 m^2/s, IBTYPE 22) into a 10 km x 1 km channel with
               quadratic friction and zeta = 0 at the outlet. Exact: steady 1D
               backwater profile (river_steady).
river_dry      The same with the upstream 1.7 km, including the inlet, dry at t=0.
"""
import argparse
import cmath
import math
import os
import random

HERE = os.path.dirname(os.path.abspath(__file__))
G = 9.81

# Thacker / Bunya parabolic bowl constants
BOWL_A = 1.6e-7      # 1/m, bottom elevation z_b = a r^2
BOWL_X = 1.0         # 1/m
BOWL_Y = 0.41884     # 1/m
BOWL_OMEGA = math.sqrt(8.0 * G * BOWL_A)
BOWL_PERIOD = 2.0 * math.pi / BOWL_OMEGA


def bowl_exact(x, y, t):
    """Exact total depth H and velocity (u, v) for the parabolic bowl."""
    c = math.cos(BOWL_OMEGA * t)
    s = math.sin(BOWL_OMEGA * t)
    den = BOWL_X + BOWL_Y * c
    r2 = x * x + y * y
    H = 1.0 / den + BOWL_A * (BOWL_Y**2 - BOWL_X**2) * r2 / den**2
    if H <= 0.0:
        return 0.0, 0.0, 0.0
    f = -BOWL_Y * BOWL_OMEGA * s / (2.0 * den)
    return H, f * x, f * y


def bowl_depth(x, y):
    """ADCIRC depth DP (positive down) for the bowl: z_b = a r^2, so DP = -a r^2."""
    return -BOWL_A * (x * x + y * y)


# --------------------------------------------------------------------------
# Mesh
# --------------------------------------------------------------------------
class Mesh:
    def __init__(self, x0, x1, y0, y1, nx, ny, jitter=0.0, seed=1):
        self.nx, self.ny = nx, ny
        dx = (x1 - x0) / nx
        dy = (y1 - y0) / ny
        rng = random.Random(seed)
        self.x, self.y = [], []
        for j in range(ny + 1):
            for i in range(nx + 1):
                xi = x0 + i * dx
                yj = y0 + j * dy
                if 0 < i < nx and 0 < j < ny and jitter > 0:
                    xi += jitter * dx * (2 * rng.random() - 1)
                    yj += jitter * dy * (2 * rng.random() - 1)
                self.x.append(xi)
                self.y.append(yj)
        self.elems = []
        for j in range(ny):
            for i in range(nx):
                n00 = self.nid(i, j)
                n10 = self.nid(i + 1, j)
                n01 = self.nid(i, j + 1)
                n11 = self.nid(i + 1, j + 1)
                if (i + j) % 2 == 0:
                    self.elems += [(n00, n10, n11), (n00, n11, n01)]
                else:
                    self.elems += [(n00, n10, n01), (n10, n11, n01)]

    def nid(self, i, j):
        """1-based node number of grid point (i, j)."""
        return j * (self.nx + 1) + i + 1

    def ccw_perimeter(self):
        """Boundary nodes counter-clockwise starting at (0, 0)."""
        nx, ny = self.nx, self.ny
        p = [self.nid(i, 0) for i in range(nx + 1)]
        p += [self.nid(nx, j) for j in range(1, ny + 1)]
        p += [self.nid(i, ny) for i in range(nx - 1, -1, -1)]
        p += [self.nid(0, j) for j in range(ny - 1, 0, -1)]
        return p

    def write_fort14(self, path, title, depth, open_bnd=None, land_bnd=None):
        """depth(x, y) -> DP. open_bnd: list of node lists (elevation BC).
        land_bnd: list of (ibtype, node list)."""
        open_bnd = open_bnd or []
        land_bnd = land_bnd or []
        with open(path, "w") as f:
            f.write(f"{title}\n")
            f.write(f"{len(self.elems)} {len(self.x)}\n")
            for k, (x, y) in enumerate(zip(self.x, self.y), 1):
                f.write(f"{k} {x:.6f} {y:.6f} {depth(x, y):.10f}\n")
            for k, (a, b, c) in enumerate(self.elems, 1):
                f.write(f"{k} 3 {a} {b} {c}\n")
            f.write(f"{len(open_bnd)} ! NOPE\n")
            f.write(f"{sum(len(s) for s in open_bnd)} ! NETA\n")
            for s in open_bnd:
                f.write(f"{len(s)} 0 ! NVDLL\n")
                f.writelines(f"{n}\n" for n in s)
            f.write(f"{len(land_bnd)} ! NBOU\n")
            f.write(f"{sum(len(s) for _, s in land_bnd)} ! NVEL\n")
            for ibtype, s in land_bnd:
                f.write(f"{len(s)} {ibtype} ! NVELL IBTYPE\n")
                f.writelines(f"{n}\n" for n in s)


def write_fort13_attrs(path, mesh, title, attrs):
    """attrs: list of (name, units, default, value(x, y)). Nodes whose value
    equals the default are omitted."""
    with open(path, "w") as f:
        f.write(f"{title}\n{len(mesh.x)}\n{len(attrs)}\n")
        for name, units, default, _ in attrs:
            f.write(f"{name}\n{units}\n1\n{default}\n")
        for name, _, default, fn in attrs:
            vals = [(k, fn(x, y)) for k, (x, y) in enumerate(zip(mesh.x, mesh.y), 1)]
            nondef = [(k, v) for k, v in vals if v != default]
            f.write(f"{name}\n{len(nondef)}\n")
            f.writelines(f"{k} {v:.12f}\n" for k, v in nondef)


def write_fort13(path, mesh, title, eta0):
    """Initial elevation via sea_surface_height_above_geoid (cold start)."""
    vals = [(k, eta0(x, y)) for k, (x, y) in enumerate(zip(mesh.x, mesh.y), 1)]
    nondef = [(k, v) for k, v in vals if v != 0.0]
    with open(path, "w") as f:
        f.write(f"{title}\n{len(mesh.x)}\n1\n")
        f.write("sea_surface_height_above_geoid\nm\n1\n0.0\n")
        f.write("sea_surface_height_above_geoid\n")
        f.write(f"{len(nondef)}\n")
        f.writelines(f"{k} {v:.12f}\n" for k, v in nondef)


# --------------------------------------------------------------------------
# fort.15
# --------------------------------------------------------------------------
def write_fort15(path, title, dt, rnday, h0, nspool, *, nolica=1, nramp=0,
                 dramp=0.0, nodal_attrs=(), tide=None, tau=0.0, nolifa=2,
                 nolibf=0, rain=None, rain_momentum=True, rain_stop=None, flux=None):
    """tide: None or (amplitude, period_s, n_open_nodes) for one constituent.
    rain: None, or a constant rain rate in mm/hr (IM=5 plus &dgRainControl).
    flux: None, or the steady normal flux (m^2/s, positive into the domain) at
    each specified-flux boundary node, in fort.14 order (NFFR=1, zero frequency)."""
    nwp = len(nodal_attrs)
    L = []

    def add(val, comment):
        L.append(f"{val:<40s} ! {comment}")

    add(title[:32], "RUNDES")
    add("DGCG-TEST", "RUNID")
    add("1", "NFOVER")
    add("1", "NABOUT")
    add(str(max(1, nspool)), "NSCREEN")
    add("0", "IHOT")
    add("1", "ICS - Cartesian")
    if rain is None:
        add("4", "IM - 2DDI with DG continuity")
    else:
        add("5", "IM - 2DDI with DG continuity + constant rain")
    add(str(nolibf), "NOLIBF - 0 linear (TAU below; 0 -> frictionless), 1 quadratic (CF below)")
    add(str(nolifa), "NOLIFA (0 linear, also linearizes DG continuity; 2 wetting/drying)")
    add(str(nolica), "NOLICA")
    add(str(nolica), "NOLICAT")
    add(str(nwp), "NWP")
    for a in nodal_attrs:
        add(a, "AttrName")
    add("0", "NCOR")
    add("0", "NTIP")
    add("0", "NWS")
    add(str(nramp), "NRAMP")
    add(f"{G}", "G")
    add("0.005", "TAU0 (unused by DG)")
    add(f"{dt}", "DTDP")
    add("0.0", "STATIM")
    add("0.0", "REFTIM")
    add(f"{rnday:.10f}", "RNDAY")
    add(f"{dramp}", "DRAMP")
    add("0.35 0.30 0.35", "A00 B00 C00")
    add(f"{h0} 0 0 0.01", "H0 NODEDRYMIN NODEWETMIN VELMIN")
    add("0.0 0.0", "SLAM0 SFEA0")
    add(f"{tau}", "TAU (NOLIBF=0, 1/s) or CF (NOLIBF=1, drag coefficient)")
    add("0.0", "ESLM - lateral viscosity (off)")
    add("0.0", "CORI")
    add("0", "NTIF")
    if tide is None:
        add("0", "NBFR")
    else:
        amp, period, nopen = tide
        add("1", "NBFR")
        add("T1", "BOUNTAG")
        add(f"{2 * math.pi / period:.12e} 1.0 0.0", "AMIG FF FACE")
        add("T1", "ALPHAE")
        for _ in range(nopen):
            L.append(f"{amp} 0.0")
    add("110.0", "ANGINN")
    if flux is not None:
        add("1", "NFFR")
        add("STEADY", "FBOUNTAG")
        add("0.0 1.0 0.0", "FAMIGT FFF FFACE")
        add("STEADY", "ALPHA")
        for q in flux:
            L.append(f"{q} 0.0")
    add("0 0.0 0.0 0", "NOUTE TOUTSE TOUTFE NSPOOLE")
    add("0", "NSTAE")
    add("0 0.0 0.0 0", "NOUTV TOUTSV TOUTFV NSPOOLV")
    add("0", "NSTAV")
    add(f"1 0.0 {rnday:.10f} {nspool}", "NOUTGE TOUTSGE TOUTFGE NSPOOLGE")
    add(f"1 0.0 {rnday:.10f} {nspool}", "NOUTGV TOUTSGV TOUTFGV NSPOOLGV")
    add("0", "NFREQ")
    add("0.0 0.0 1 0.0", "THAS THAF NHAINC FMV")
    add("0 0 0 0", "NHASE NHASV NHAGE NHAGV")
    add("0 0", "NHSTAR NHSINC")
    add("1 0 1.E-10 25", "ITITER ISLDIA CONVCR ITMAX")
    if rain is not None:
        stop = "" if rain_stop is None else f", rainStop={rain_stop}"
        L.append(f"&dgRainControl rainRate={rain}, "
                 f"rainMomentum={'.true.' if rain_momentum else '.false.'}{stop} /")
    with open(path, "w") as f:
        f.write("\n".join(L) + "\n")


# --------------------------------------------------------------------------
# Cases
# --------------------------------------------------------------------------
def case_lake_at_rest(outdir, dx=50.0, h0=0.01):
    """4 km x 2 km closed basin, depth 1 m, Gaussian island emerging 1 m above
    the datum, and a beach rising to 2 m above the datum on the east side."""
    Lx, Ly = 4000.0, 2000.0
    nx, ny = round(Lx / dx), round(Ly / dx)
    m = Mesh(0, Lx, 0, Ly, nx, ny, jitter=0.2, seed=7)

    def depth(x, y):
        d = 1.0 - 2.0 * math.exp(-((x - 1500) ** 2 + (y - 1000) ** 2) / 400.0**2)
        d -= 0.003 * max(0.0, x - 3000.0)
        return d

    perim = m.ccw_perimeter()
    m.write_fort14(os.path.join(outdir, "fort.14"), f"lake_at_rest dx={dx}", depth,
                   land_bnd=[(0, perim + [perim[0]])])
    dt = round(0.1 * dx / math.sqrt(G * 1.0), 3)
    rnday = 3600.0 / 86400.0
    nsteps = round(rnday * 86400 / dt)
    write_fort15(os.path.join(outdir, "fort.15"), "lake at rest", dt, rnday, h0,
                 nspool=max(1, nsteps // 12), nolica=1)
    return dict(dt=dt, nsteps=nsteps, ne=len(m.elems), np=len(m.x))


def case_bowl(outdir, dx=100.0, h0=1e-3, periods=2.0):
    """Thacker's parabolic bowl on [-4000, 4000]^2 (Bunya et al. 2009, 4.5)."""
    L = 4000.0
    n = round(2 * L / dx)
    m = Mesh(-L, L, -L, L, n, n, jitter=0.2, seed=11)
    perim = m.ccw_perimeter()
    m.write_fort14(os.path.join(outdir, "fort.14"), f"parabolic_bowl dx={dx}",
                   bowl_depth, land_bnd=[(0, perim + [perim[0]])])

    def eta0(x, y):
        H, _, _ = bowl_exact(x, y, 0.0)
        return max(H, h0) - bowl_depth(x, y)

    write_fort13(os.path.join(outdir, "fort.13"), m, "parabolic bowl initial elevation", eta0)
    # max wave speed ~ sqrt(g H_max) + |u|max ~ 2.6 + 2.5 m/s
    dt = round(0.1 * dx / 5.0, 3)
    rnday = periods * BOWL_PERIOD / 86400.0
    nsteps = round(rnday * 86400 / dt)
    nspool = max(1, round(BOWL_PERIOD / 8 / dt))   # output every tau/8
    write_fort15(os.path.join(outdir, "fort.15"), "parabolic bowl", dt, rnday, h0,
                 nspool=nspool, nolica=1,
                 nodal_attrs=("sea_surface_height_above_geoid",))
    return dict(dt=dt, nsteps=nsteps, ne=len(m.elems), np=len(m.x),
                period=BOWL_PERIOD)


def case_beach(outdir, dx=200.0, h0=0.01, amp=1.0, period=43200.0, rnday=2.0, cf=0.0):
    """14 km x 1.2 km channel. Depth 5 m at the open boundary (x=0), rising
    linearly to 2 m above datum at x=14 km. Tidal elevation at x=0."""
    Lx, Ly = 14000.0, 1200.0
    nx, ny = round(Lx / dx), max(2, round(Ly / dx))
    m = Mesh(0, Lx, 0, Ly, nx, ny, jitter=0.2, seed=3)

    def depth(x, y):
        return 5.0 * (1.0 - x / 10000.0)

    # Open boundary along x=0 (top to bottom); land runs CCW from (0,0) to (0,Ly)
    open_nodes = [m.nid(0, j) for j in range(ny, -1, -1)]
    land = [m.nid(i, 0) for i in range(nx + 1)]
    land += [m.nid(nx, j) for j in range(1, ny + 1)]
    land += [m.nid(i, ny) for i in range(nx - 1, -1, -1)]
    m.write_fort14(os.path.join(outdir, "fort.14"), f"sloping_beach dx={dx}", depth,
                   open_bnd=[open_nodes], land_bnd=[(0, land)])
    dt = round(0.15 * dx / math.sqrt(G * 6.0), 3)
    nsteps = round(rnday * 86400 / dt)
    write_fort15(os.path.join(outdir, "fort.15"), "tidal sloping beach", dt, rnday, h0,
                 nspool=max(1, round(1800 / dt)), nolica=1, nramp=1, dramp=0.25,
                 tide=(amp, period, len(open_nodes)),
                 nolibf=1 if cf > 0 else 0, tau=cf)
    return dict(dt=dt, nsteps=nsteps, ne=len(m.elems), np=len(m.x))


# Lynch & Gray quarter annulus: depth h = ANN_H0 r^2 between ANN_R1 and ANN_R2,
# M2 elevation at r = ANN_R2, no flow through the other boundaries, linear friction.
ANN_R1, ANN_R2 = 60960.0, 152400.0
ANN_H0 = 3.048 / ANN_R1**2          # 1/m
ANN_PERIOD = 44712.0                 # s (M2, as in the testsuite case)
ANN_TAU = 1.0e-4                     # 1/s
ANN_AMP = 0.01                       # m; small, so the linear solution applies


def annulus_exact(r, amp=ANN_AMP, tau=ANN_TAU):
    """Complex amplitudes (Z, U) at radius r of zeta = Re(Z e^{i w t}) and the
    radial velocity u_r = Re(U e^{i w t}) for the linearized equations
    i w Z + (1/r) d(r h U)/dr = 0,  (i w + tau) U = -g dZ/dr,
    with Z(R2) = amp and dZ/dr(R1) = 0. Z = A1 r^s1 + A2 r^s2, s^2 + 2 s - kappa = 0."""
    w = 2.0 * math.pi / ANN_PERIOD
    kappa = 1j * w * (1j * w + tau) / (G * ANN_H0)
    sq = cmath.sqrt(1.0 + kappa)
    s1, s2 = -1.0 + sq, -1.0 - sq
    a11, a12 = ANN_R2**s1, ANN_R2**s2
    a21, a22 = s1 * ANN_R1 ** (s1 - 1), s2 * ANN_R1 ** (s2 - 1)
    det = a11 * a22 - a12 * a21
    A1, A2 = amp * a22 / det, -amp * a21 / det
    Z = A1 * r**s1 + A2 * r**s2
    dZ = A1 * s1 * r ** (s1 - 1) + A2 * s2 * r ** (s2 - 1)
    U = -G * dZ / (1j * w + tau)
    return Z, U


def case_annulus(outdir, dx=15240.0, h0=0.01, cycles=6.0):
    """Lynch & Gray quarter annulus with linear friction. dx is the radial
    spacing; dx=15240 gives the testsuite resolution (6 radial x 8 angular cells)."""
    nr = round((ANN_R2 - ANN_R1) / dx)
    nth = round(8 * 15240.0 / dx)
    m = Mesh(ANN_R1, ANN_R2, 0.0, math.pi / 2, nr, nth)
    for k, (r, th) in enumerate(zip(m.x, m.y)):
        m.x[k], m.y[k] = r * math.cos(th), r * math.sin(th)

    def depth(x, y):
        return ANN_H0 * (x * x + y * y)

    # Open boundary: outer arc, CCW. Land: CCW from the open boundary's last node.
    open_nodes = [m.nid(nr, j) for j in range(nth + 1)]
    land = [m.nid(i, nth) for i in range(nr, -1, -1)]
    land += [m.nid(0, j) for j in range(nth - 1, -1, -1)]
    land += [m.nid(i, 0) for i in range(1, nr + 1)]
    m.write_fort14(os.path.join(outdir, "fort.14"), f"quarter_annulus dx={dx:g}", depth,
                   open_bnd=[open_nodes], land_bnd=[(0, land)])
    steps_per_cycle = 256 * round(15240.0 / dx)
    dt = ANN_PERIOD / steps_per_cycle
    rnday = cycles * ANN_PERIOD / 86400.0
    write_fort15(os.path.join(outdir, "fort.15"), "quarter annulus (linear)", dt, rnday, h0,
                 nspool=steps_per_cycle // 32, nolica=0, nramp=1, dramp=1.0,
                 tide=(ANN_AMP, ANN_PERIOD, len(open_nodes)), tau=ANN_TAU, nolifa=0)
    return dict(dt=dt, nsteps=round(rnday * 86400 / dt), ne=len(m.elems), np=len(m.x))


# Near-resonant gulf: flat channel 0 <= x <= GULF_L, closed at x = 0, M2 elevation
# at x = GULF_L, linear equations with linear friction. GULF_L is 0.9 of the
# quarter wavelength, so the head amplitude is 6.1 GULF_AMP (Gulf of Maine-like) and
# very sensitive to dissipation: 1e-6 1/s of extra damping lowers it by ~0.9%.
GULF_L = 315000.0
GULF_W = 40000.0
GULF_H = 100.0
GULF_PERIOD = 44712.0
GULF_TAU = 1.0e-5
GULF_AMP = 0.1


def gulf_exact(x, amp=GULF_AMP, tau=GULF_TAU):
    """Complex amplitudes (Z, U) of zeta = Re(Z e^{i w t}) and u = Re(U e^{i w t})
    for i w Z + h dU/dx = 0, (i w + tau) U = -g dZ/dx, Z(L) = amp, dZ/dx(0) = 0:
    Z = amp cos(k x)/cos(k L), k^2 = (w^2 - i w tau)/(g h)."""
    w = 2.0 * math.pi / GULF_PERIOD
    k = cmath.sqrt((w * w - 1j * w * tau) / (G * GULF_H))
    Z = amp * cmath.cos(k * x) / cmath.cos(k * GULF_L)
    U = G * amp * k * cmath.sin(k * x) / cmath.cos(k * GULF_L) / (1j * w + tau)
    return Z, U


def case_resonant_gulf(outdir, dx=10000.0, h0=0.01, cycles=48.0, jitter=0.0):
    """Near-resonant gulf (see GULF_* above). Linear: NOLIFA=0, NOLICA=0,
    linear friction TAU. Structured mesh; jitter > 0 perturbs interior nodes (seeded).
    Spin-up: the free resonant mode excited by the start decays only as
    exp(-TAU t / 2), so 12 cycles leave ~3% (and -4 deg) in the last-cycle fit,
    the same in DG and GWCE. 48 cycles leave ~2e-4."""
    nx, ny = round(GULF_L / dx), max(2, round(GULF_W / dx))
    m = Mesh(0.0, GULF_L, 0.0, GULF_W, nx, ny, jitter=jitter, seed=5)
    # Open boundary: x = L, bottom to top. Land: CCW from its last node back to its first.
    open_nodes = [m.nid(nx, j) for j in range(ny + 1)]
    land = [m.nid(i, ny) for i in range(nx, -1, -1)]
    land += [m.nid(0, j) for j in range(ny - 1, -1, -1)]
    land += [m.nid(i, 0) for i in range(1, nx + 1)]
    m.write_fort14(os.path.join(outdir, "fort.14"), f"resonant_gulf dx={dx:g}",
                   lambda x, y: GULF_H, open_bnd=[open_nodes], land_bnd=[(0, land)])
    steps_per_cycle = 512 * max(1, round(20000.0 / dx))
    dt = GULF_PERIOD / steps_per_cycle
    rnday = cycles * GULF_PERIOD / 86400.0
    write_fort15(os.path.join(outdir, "fort.15"), "resonant gulf (linear)", dt, rnday, h0,
                 nspool=steps_per_cycle // 32, nolica=0, nramp=1, dramp=1.0,
                 tide=(GULF_AMP, GULF_PERIOD, len(open_nodes)), tau=GULF_TAU, nolifa=0)
    return dict(dt=dt, nsteps=round(rnday * 86400 / dt), ne=len(m.elems), np=len(m.x))


def case_beach_fric(outdir, dx=200.0, h0=0.01):
    """The beach case with quadratic bottom friction (Cd = 0.0025)."""
    return case_beach(outdir, dx=dx, h0=h0, cf=0.0025)


def case_rain_basin(outdir, dx=50.0, h0=1e-3, rain=100.0, hours=1.0, cf=0.0025,
                    rain_stop=None):
    """2 km x 1 km closed basin. The bed rises linearly from 1 m below the
    datum at x=0 to 1 m above it at x=2 km, so with zeta=0 the east half is dry
    land. Constant rain (mm/hr) for `hours`; quadratic friction cf."""
    Lx, Ly = 2000.0, 1000.0
    nx, ny = round(Lx / dx), round(Ly / dx)
    m = Mesh(0, Lx, 0, Ly, nx, ny, jitter=0.2, seed=5)

    def depth(x, y):
        return 1.0 - 2.0 * x / Lx

    perim = m.ccw_perimeter()
    m.write_fort14(os.path.join(outdir, "fort.14"), f"rain_basin dx={dx:g}", depth,
                   land_bnd=[(0, perim + [perim[0]])])
    dt = round(0.1 * dx / math.sqrt(G * 1.2), 3)
    rnday = hours * 3600.0 / 86400.0
    nsteps = round(rnday * 86400 / dt)
    write_fort15(os.path.join(outdir, "fort.15"), "rain on a half-dry basin", dt, rnday, h0,
                 nspool=max(1, round(300 / dt)), nolica=1,
                 nolibf=1 if cf > 0 else 0, tau=cf, rain=rain, rain_stop=rain_stop)
    rain_s = hours * 3600.0 if rain_stop is None else min(rain_stop, hours * 3600.0)
    return dict(dt=dt, nsteps=nsteps, ne=len(m.elems), np=len(m.x), area=Lx * Ly,
                rain_m=rain / 3.6e6 * rain_s)


# Rain on a tilted plane (kinematic-wave runoff)
PLANE_L = 200.0      # plane length (m), wall at x=0, draining toward +x
PLANE_S0 = 0.005     # plane slope
PLANE_ZEND = 0.5     # bed elevation above datum at the foot of the plane (m)
PLANE_N = 0.03       # Manning n
PLANE_RAMP = 20.0    # ramp from the plane foot down to the reservoir floor (m)
PLANE_RES = 100.0    # reservoir length (m)
PLANE_ZRES = -1.0    # reservoir floor elevation (m)


def plane_bed(x):
    """Bed elevation above datum (m)."""
    if x <= PLANE_L:
        return PLANE_ZEND + PLANE_S0 * (PLANE_L - x)
    if x <= PLANE_L + PLANE_RAMP:
        f = (x - PLANE_L) / PLANE_RAMP
        return PLANE_ZEND + f * (PLANE_ZRES - PLANE_ZEND)
    return PLANE_ZRES


def plane_exact(x, t, rate):
    """Kinematic-wave depth (m) on the plane at distance x from the wall for
    rain rate `rate` (m/s) starting at t=0 on a dry plane."""
    alpha = math.sqrt(PLANE_S0) / PLANE_N
    return min(rate * t, (rate * max(x, 0.0) / alpha) ** 0.6)


def plane_exact_stop(x, t, rate, t_stop):
    """Kinematic-wave depth (m) when rain stops at t_stop >= t_c (the plane is
    at steady state). After t_stop a characteristic leaves x0 with the steady
    depth h and speed (5/3) alpha h^(2/3), so h(x, t) solves
    x = alpha h^(5/3) / R + (5/3) alpha h^(2/3) (t - t_stop)."""
    if t <= t_stop:
        return plane_exact(x, t, rate)
    alpha = math.sqrt(PLANE_S0) / PLANE_N
    x = max(x, 0.0)
    lo, hi = 0.0, (rate * x / alpha) ** 0.6
    for _ in range(80):
        h = 0.5 * (lo + hi)
        if alpha * h ** (5.0 / 3.0) / rate + 5.0 / 3.0 * alpha * h ** (2.0 / 3.0) * (t - t_stop) > x:
            hi = h
        else:
            lo = h
    return 0.5 * (lo + hi)


def plane_tc(rate):
    """Time of concentration (s): the plane reaches steady state."""
    alpha = math.sqrt(PLANE_S0) / PLANE_N
    return (PLANE_L / (alpha * rate ** (2.0 / 3.0))) ** 0.6


def case_rain_plane(outdir, dx=5.0, h0=1e-3, rain=100.0, rain_momentum=True, tend=None,
                    rain_stop=None):
    """Dry 200 m plane (slope 0.005, Manning 0.03) draining into a closed
    reservoir at zeta=0. Constant rain (mm/hr) on the whole domain."""
    Lx, Ly = PLANE_L + PLANE_RAMP + PLANE_RES, 20.0
    nx, ny = round(Lx / dx), max(2, round(Ly / dx))
    m = Mesh(0, Lx, 0, Ly, nx, ny, jitter=0.2, seed=13)
    perim = m.ccw_perimeter()
    m.write_fort14(os.path.join(outdir, "fort.14"), f"rain_plane dx={dx:g}",
                   lambda x, y: -plane_bed(x), land_bnd=[(0, perim + [perim[0]])])
    write_fort13_attrs(os.path.join(outdir, "fort.13"), m, "rain plane Manning n",
                       [("mannings_n_at_sea_floor", "s/m^(1/3)", PLANE_N,
                         lambda x, y: PLANE_N)])
    rate = rain / 3.6e6
    tc = plane_tc(rate)
    tend = tend or 2.5 * tc
    dt = round(min(0.25, 0.1 * dx / (math.sqrt(G * (PLANE_ZEND - PLANE_ZRES)) + 1.0)), 3)
    rnday = tend / 86400.0
    nsteps = round(tend / dt)
    write_fort15(os.path.join(outdir, "fort.15"), "rain on a tilted plane", dt, rnday, h0,
                 nspool=max(1, round(60 / dt)), nolica=1, nolibf=1, tau=0.0,
                 nodal_attrs=("mannings_n_at_sea_floor",), rain=rain,
                 rain_momentum=rain_momentum, rain_stop=rain_stop)
    return dict(dt=dt, nsteps=nsteps, ne=len(m.elems), np=len(m.x), tc=tc)


def case_rain_basin_stop(outdir, dx=50.0, h0=1e-3):
    """rain_basin with 1 h of rain, then 2 h of drainage."""
    return case_rain_basin(outdir, dx=dx, h0=h0, hours=3.0, rain_stop=3600.0)


def case_rain_plane_stop(outdir, dx=5.0, h0=1e-3, rain=100.0):
    """rain_plane with rain stopping at 1.5 t_c (not a whole number of steps),
    run to 5.5 t_c."""
    tc = plane_tc(rain / 3.6e6)
    info = case_rain_plane(outdir, dx=dx, h0=h0, rain=rain, tend=5.5 * tc,
                           rain_stop=round(1.5 * tc, 3))
    info["t_stop"] = round(1.5 * tc, 3)
    return info


# River inflow into a straight channel
RIVER_LX, RIVER_LY = 10000.0, 1000.0
RIVER_Q = 2.0        # inflow per unit width (m^2/s)
RIVER_CD = 0.0025    # quadratic drag coefficient


def river_bed_depth(x, dry):
    """DP (positive down). Flat 5 m, or (dry) rising from 5 m at the outlet
    (x = Lx) to 1 m above the datum at the inlet (x = 0)."""
    return 5.0 - 6.0 * (1.0 - x / RIVER_LX) if dry else 5.0


def river_steady(xs, dry, q=RIVER_Q, cd=RIVER_CD, n=4000, advect=True):
    """Steady 1D backwater profile zeta(x) for the river cases: zeta = 0 at
    x = Lx and, with u = q/H, H = DP + zeta, a = q^2/H^3,
        (g - a) dzeta/dx = -cd a + a dDP/dx      (advect=True, NOLICA=1)
              g dzeta/dx = -cd a                 (advect=False, NOLICA=0).
    Integrated upstream with RK4; returns zeta at the points xs."""
    def f(x, z):
        H = river_bed_depth(x, dry) + z
        dddx = 6.0 / RIVER_LX if dry else 0.0
        a = q * q / H**3
        if not advect:
            return -cd * a / G
        return (-cd * a + a * dddx) / (G - a)
    h = -RIVER_LX / n
    xg, zg = [RIVER_LX], [0.0]
    x, z = RIVER_LX, 0.0
    for _ in range(n):
        k1 = f(x, z)
        k2 = f(x + h / 2, z + h / 2 * k1)
        k3 = f(x + h / 2, z + h / 2 * k2)
        k4 = f(x + h, z + h * k3)
        z += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        x += h
        xg.append(x)
        zg.append(z)
    xg.reverse()
    zg.reverse()
    out = []
    for xi in xs:
        k = min(max(int((xi - xg[0]) / (-h)), 0), n - 1)
        w = (xi - xg[k]) / (xg[k + 1] - xg[k])
        out.append(zg[k] + w * (zg[k + 1] - zg[k]))
    return out


def case_river_channel(outdir, dx=100.0, h0=0.01, dry=False, ibtype=22, rnday=1.0):
    """10 km x 1 km channel with quadratic friction. Steady river inflow
    RIVER_Q (m^2/s) through a specified-flux boundary at x = 0 (IBTYPE
    `ibtype`), zeta = 0 at x = Lx, walls along y = 0 and y = Ly. Flat 5 m
    bed, or (dry=True) a bed rising to 1 m above the datum at the inlet so
    the upstream 1.7 km starts dry. Runs to the steady backwater profile."""
    nx, ny = round(RIVER_LX / dx), max(2, round(RIVER_LY / dx))
    m = Mesh(0, RIVER_LX, 0, RIVER_LY, nx, ny, jitter=0.2, seed=17)
    # CCW: south wall, outlet, north wall, river inlet. The inlet's last node
    # (0,0) is also the first node of the south wall, which is not the
    # segment before it (tests the momentum-list de-duplication).
    south = [m.nid(i, 0) for i in range(nx + 1)]
    outlet = [m.nid(nx, j) for j in range(ny + 1)]
    north = [m.nid(i, ny) for i in range(nx, -1, -1)]
    inlet = [m.nid(0, j) for j in range(ny, -1, -1)]
    title = f"river_{'dry' if dry else 'channel'} dx={dx:g} ibtype={ibtype}"
    m.write_fort14(os.path.join(outdir, "fort.14"), title,
                   lambda x, y: river_bed_depth(x, dry),
                   open_bnd=[outlet], land_bnd=[(0, south), (0, north), (ibtype, inlet)])
    dt = round(0.15 * dx / (math.sqrt(G * 5.0) + 2.0), 3)
    write_fort15(os.path.join(outdir, "fort.15"), title, dt, rnday, h0,
                 nspool=max(1, round(3600 / dt)), nolica=1, nramp=1, dramp=0.1,
                 tide=(0.0, 86400.0, len(outlet)), nolibf=1, tau=RIVER_CD,
                 flux=[RIVER_Q] * len(inlet))
    return dict(dt=dt, nsteps=round(rnday * 86400 / dt), ne=len(m.elems), np=len(m.x),
                inflow_m3s=RIVER_Q * RIVER_LY)


def case_river_dry(outdir, dx=100.0, h0=0.01):
    """river_channel with the upstream reach initially dry."""
    return case_river_channel(outdir, dx=dx, h0=h0, dry=True)


CASES = {"lake_at_rest": case_lake_at_rest, "bowl": case_bowl, "beach": case_beach,
         "beach_fric": case_beach_fric,
         "annulus": case_annulus, "rain_basin": case_rain_basin,
         "rain_plane": case_rain_plane, "rain_basin_stop": case_rain_basin_stop,
         "rain_plane_stop": case_rain_plane_stop, "resonant_gulf": case_resonant_gulf,
         "river_channel": case_river_channel, "river_dry": case_river_dry}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cases", nargs="*", help="cases to generate (default: all)")
    ap.add_argument("--dx", type=float, help="mesh spacing (m)")
    ap.add_argument("--h0", type=float, help="minimum depth H0 (m)")
    ap.add_argument("--out", help="output root (default: cases/)")
    ap.add_argument("--list", action="store_true")
    args = ap.parse_args()
    if args.list:
        print("\n".join(CASES))
        return
    root = args.out or os.path.join(HERE, "cases")
    for name in args.cases or CASES:
        kw = {}
        if args.dx:
            kw["dx"] = args.dx
        if args.h0:
            kw["h0"] = args.h0
        sub = name if not args.dx else f"{name}_dx{args.dx:g}"
        outdir = os.path.join(root, sub)
        os.makedirs(outdir, exist_ok=True)
        info = CASES[name](outdir, **kw)
        print(f"{sub:24s} " + " ".join(f"{k}={v:.6g}" if isinstance(v, float) else f"{k}={v}"
                                       for k, v in info.items()))


if __name__ == "__main__":
    main()
