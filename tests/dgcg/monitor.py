#!/usr/bin/env python3
"""Read-only web monitor for DG-CG test runs.

    ~/venvs/adcirc/bin/python tests/dgcg/monitor.py [--runs DIR ...] [--host H] [--port P]

Serves one page that lists every run directory (any directory containing a
fort.14, up to two levels below each --runs root; default tests/dgcg/runs)
and shows, refreshing while a run is in progress:

  * status: running / finished / aborted / stopped, progress and ETA (from
    log.txt and the running adcirc process), and the tail of log.txt;
  * mass balance plots from dg_mass_balance.txt (&dgControl massCheck=.true.);
  * mesh plots of elevation, speed, total depth, bathymetry, and for the
    parabolic bowl the error against Thacker's solution, for each fort.63 /
    fort.64 snapshot, with drag-to-zoom.

It binds to 0.0.0.0 by default so other machines on the LAN can connect.
There is no authentication, and nothing in the page can modify files or
start processes. Needs numpy and matplotlib (the ~/venvs/adcirc venv).
"""
import argparse
import collections
import io
import json
import math
import os
import re
import socket
import sys
import threading
import time
import urllib.parse
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import numpy as np
import matplotlib

matplotlib.use("Agg")
from matplotlib.backends.backend_agg import FigureCanvasAgg  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402
import matplotlib.tri as mtri  # noqa: E402
import matplotlib.cm  # noqa: E402,F401
import matplotlib.colors  # noqa: E402,F401

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gen_cases  # noqa: E402

DRY = -99999.0
PLOT_LOCK = threading.Lock()   # matplotlib is not thread safe
PAGE = os.path.join(HERE, "monitor.html")


# --------------------------------------------------------------------------
# File readers (cached by path and mtime/size)
# --------------------------------------------------------------------------

def _stamp(path):
    try:
        st = os.stat(path)
        return (st.st_mtime_ns, st.st_size, st.st_ino)
    except FileNotFoundError:
        return None


class Mesh:
    def __init__(self, path):
        with open(path) as f:
            self.title = f.readline().strip()
            ne, npn = map(int, f.readline().split()[:2])
            # Take only the leading fields: lines may carry trailing "! ..."
            # comments, which ADCIRC's list-directed reads ignore.
            nodes = np.array([f.readline().split()[:4] for _ in range(npn)], dtype=float)
            elems = np.array([f.readline().split()[:5] for _ in range(ne)], dtype=np.int64)
        self.x, self.y, self.dp = nodes[:, 1], nodes[:, 2], nodes[:, 3]
        self.tri = elems[:, 2:5] - 1
        self.npn, self.ne = npn, ne
        self.triang = mtri.Triangulation(self.x, self.y, self.tri)


_mesh_cache = {}


def get_mesh(run):
    path = os.path.join(run, "fort.14")
    st = _stamp(path)
    hit = _mesh_cache.get(path)
    if hit and hit[0] == st:
        return hit[1]
    m = Mesh(path)
    _mesh_cache[path] = (st, m)
    return m


class GlobalOutput:
    """Incremental index of a full-format ASCII ADCIRC global file (fort.63/64).

    The file may still be growing; only complete snapshots are indexed.
    """

    def __init__(self, path, ncol):
        self.path, self.ncol = path, ncol
        self.lock = threading.Lock()
        self._reset()

    def _reset(self):
        self.ino = None
        self.npn = None
        self.pos = 0          # byte offset after the last complete snapshot
        self.snaps = []       # (time, it, offset of first data line)

    def refresh(self):
        with self.lock:
            st = _stamp(self.path)
            if st is None:
                self._reset()
                return
            if st[2] != self.ino or st[1] < self.pos:
                self._reset()
                self.ino = st[2]
            with open(self.path, "rb") as f:
                if self.npn is None:
                    f.readline()
                    hdr = f.readline()
                    if not hdr.endswith(b"\n"):
                        return
                    self.npn = int(hdr.split()[1])
                    self.pos = f.tell()
                f.seek(self.pos)
                while True:
                    line = f.readline()
                    if not line.endswith(b"\n") or not line.strip():
                        break
                    p = line.split()
                    t, it = float(p[0]), int(p[1])
                    off = f.tell()
                    ok = True
                    for _ in range(self.npn):
                        if not f.readline().endswith(b"\n"):
                            ok = False
                            break
                    if not ok:
                        break
                    self.snaps.append((t, it, off))
                    self.pos = f.tell()

    def read(self, k):
        t, it, off = self.snaps[k]
        with open(self.path, "rb") as f:
            f.seek(off)
            lines = [f.readline() for _ in range(self.npn)]
        a = np.array(b" ".join(lines).split(), dtype=float).reshape(self.npn, -1)
        return t, it, a[:, 1:1 + self.ncol]


_out_cache = {}


def get_output(run, name, ncol):
    path = os.path.join(run, name)
    g = _out_cache.get(path)
    if g is None:
        g = _out_cache[path] = GlobalOutput(path, ncol)
    g.refresh()
    return g


def read_mass(run):
    path = os.path.join(run, "dg_mass_balance.txt")
    try:
        with open(path) as f:
            text = f.read()
    except FileNotFoundError:
        return None
    if not text.endswith("\n"):
        text = text[: text.rfind("\n") + 1]
    rows = [l for l in text.splitlines() if l.strip() and not l.startswith("#")]
    if not rows:
        return np.zeros((0, 10))
    return np.array(" ".join(rows).split(), dtype=float).reshape(len(rows), -1)


def fort15_params(run):
    """DT and RNDAY by their trailing comments (works for the cases here)."""
    out = {}
    try:
        lines = open(os.path.join(run, "fort.15"), errors="replace").read().splitlines()
    except FileNotFoundError:
        return out
    for line in lines:
        val, _, comment = line.partition("!")
        c = comment.strip().upper()
        try:
            if c.split()[:1] == ["H0"]:
                out["h0"] = float(val.split()[0])
            elif c.startswith("RNDAY"):
                out["rnday"] = float(val.split()[0])
            elif c.startswith("DTDP") or c.startswith("DT ") or c == "DT":
                out["dt"] = float(val.split()[0])
        except (ValueError, IndexError):
            pass
    return out


LOG_STEP = re.compile(r"TIME STEP =\s*(\d+)\s+([\d.]+)% COMPLETE.*TIME =\s*(\S+)")


def log_info(run, ntail=40):
    path = os.path.join(run, "log.txt")
    try:
        with open(path, "rb") as f:
            f.seek(0, os.SEEK_END)
            size = f.tell()
            f.seek(max(0, size - 200_000))
            text = f.read().decode(errors="replace")
    except FileNotFoundError:
        return {"tail": "", "exists": False}
    lines = text.splitlines()
    info = {"exists": True, "tail": "\n".join(lines[-ntail:]), "mtime": os.path.getmtime(path)}
    for line in reversed(lines):
        m = LOG_STEP.search(line)
        if m:
            info.update(step=int(m.group(1)), pct=float(m.group(2)), time=float(m.group(3)))
            break
    info["finished"] = "terminating normally" in text
    err = [l.strip() for l in lines
           if ("ERROR" in l and "NONFATAL" not in l and "WARNING" not in l) or "Mass violation" in l]
    info["error"] = err[-1] if err else None
    return info


def adcirc_process(run):
    """(pid, start time) of an adcirc/padcirc process whose cwd is `run`."""
    real = os.path.realpath(run)
    hz = os.sysconf("SC_CLK_TCK")
    try:
        boot = time.time() - float(open("/proc/uptime").read().split()[0])
    except OSError:
        return None
    for pid in os.listdir("/proc"):
        if not pid.isdigit():
            continue
        try:
            if os.path.realpath(f"/proc/{pid}/cwd") != real:
                continue
            exe = os.path.basename(open(f"/proc/{pid}/cmdline", "rb").read().split(b"\0")[0]).decode()
            if "adcirc" not in exe:
                continue
            stat = open(f"/proc/{pid}/stat").read()
            start_ticks = int(stat.rsplit(")", 1)[1].split()[19])
            return int(pid), boot + start_ticks / hz
        except (OSError, ValueError, IndexError):
            continue
    return None


# --------------------------------------------------------------------------
# Runs
# --------------------------------------------------------------------------

class Runs:
    def __init__(self, roots):
        self.roots = [os.path.abspath(r) for r in roots]

    def scan(self):
        found = {}
        for root in self.roots:
            if not os.path.isdir(root):
                continue
            base = os.path.basename(root.rstrip("/"))
            for dirpath, dirnames, filenames in os.walk(root):
                depth = os.path.relpath(dirpath, root).count(os.sep) + (dirpath != root)
                if depth >= 2:
                    dirnames[:] = []
                dirnames.sort()
                if "fort.14" in filenames:
                    rel = os.path.relpath(dirpath, root)
                    name = base if rel == "." else f"{base}/{rel}"
                    found[name] = dirpath
        return found

    def path(self, name):
        return self.scan().get(name)   # only names we listed: no path traversal


def run_status(name, run):
    log = log_info(run)
    mass = read_mass(run)
    params = fort15_params(run)
    proc = adcirc_process(run)
    total = params.get("rnday", 0.0) * 86400.0 or None
    t_now = log.get("time")
    if mass is not None and len(mass):
        t_mass = float(mass[-1, 1])
        t_now = max(t_now or 0.0, t_mass)
    progress = (t_now / total) if (t_now is not None and total) else None
    if proc:
        state = "running"
    elif log.get("finished"):
        state = "finished"
    elif log.get("error"):
        state = "aborted"
    elif log.get("exists"):
        state = "stopped"
    else:
        state = "not started"
    eta = elapsed = None
    if proc:
        elapsed = time.time() - proc[1]
        if progress and progress > 1e-3:
            eta = elapsed * (1.0 - progress) / progress
    out = {
        "name": name, "state": state, "pid": proc[0] if proc else None,
        "sim_time": t_now, "sim_total": total, "progress": progress,
        "elapsed": elapsed, "eta": eta, "dt": params.get("dt"),
        "error": log.get("error"), "log_tail": log.get("tail", ""),
        "mass_mtime": os.path.getmtime(os.path.join(run, "dg_mass_balance.txt")) if mass is not None else None,
        "has_mass": mass is not None,
    }
    if mass is not None and len(mass):
        last = mass[-1]
        out["mass"] = {
            "steps": int(last[0]), "max_rel_global": float(np.max(np.abs(mass[:, 6]))),
            "max_local": float(np.max(mass[:, 7])), "n_wet": int(last[9]),
        }
    try:
        mesh = get_mesh(run)
        out.update(title=mesh.title, ne=mesh.ne, np=mesh.npn)
    except Exception as e:  # noqa: BLE001
        out.update(title=f"(fort.14 unreadable: {e})")
    g63 = get_output(run, "fort.63", 1)
    g64 = get_output(run, "fort.64", 2)
    out["snaps63"] = [s[0] for s in g63.snaps]
    out["snaps64"] = [s[0] for s in g64.snaps]
    out["is_bowl"] = out.get("title", "").startswith("parabolic_bowl")
    return out


# --------------------------------------------------------------------------
# Plots
# --------------------------------------------------------------------------

def _png(fig):
    buf = io.BytesIO()
    FigureCanvasAgg(fig).print_png(buf)
    return buf.getvalue()


def plot_mass(run, width=9.0):
    m = read_mass(run)
    fig = Figure(figsize=(width, 7.0), dpi=100, layout="constrained")
    axs = fig.subplots(3, 1, sharex=True)
    if m is None or len(m) == 0:
        axs[0].text(0.5, 0.5, "no dg_mass_balance.txt yet\n(run with &dgControl massCheck=.true.)",
                    ha="center", va="center", transform=axs[0].transAxes)
        return _png(fig)
    t = m[:, 1] / 3600.0
    floor = 1e-18   # exact zeros would otherwise drag the log axis to 1e-300
    axs[0].semilogy(t, np.maximum(np.abs(m[:, 6]), floor), lw=0.8)
    axs[0].set_ylabel("|global err| / V0")
    axs[1].semilogy(t, np.maximum(m[:, 7], floor), lw=0.8, color="C1")
    axs[1].set_ylabel("max |r_K| / A_K  (m)")
    axs[2].plot(t, m[:, 9], lw=0.8, color="C2")
    axs[2].set_ylabel("wet elements")
    axs[2].set_xlabel("time (h)")
    for ax in axs[:2]:
        ax.axhline(1e-12, color="0.6", ls=":", lw=0.8)
    for ax in axs:
        ax.grid(alpha=0.3)
    return _png(fig)


VARS = {
    "zeta": "elevation ζ (m)",
    "speed": "speed |u| (m/s)",
    "depth": "total depth H = ζ + b (m)",
    "bathy": "bathymetry b (m, positive down)",
    "bowl_err": "ζ − ζ_exact (m)",
}


def plot_field(run, var, k, opts):
    mesh = get_mesh(run)
    tri = mesh.triang
    wet = np.ones(mesh.npn, bool)
    t = None
    vec = None
    if var == "bathy":
        vals = mesh.dp.copy()
    else:
        g63 = get_output(run, "fort.63", 1)
        if var == "speed":
            g64 = get_output(run, "fort.64", 2)
            t, _, uv = g64.read(k)
            vals = np.hypot(uv[:, 0], uv[:, 1])
            vec = uv
            # mask with the matching elevation snapshot if there is one
            match = [i for i, s in enumerate(g63.snaps) if abs(s[0] - t) < 1e-6 * max(1.0, abs(t))]
            if match:
                wet = g63.read(match[0])[2][:, 0] != DRY
        else:
            t, _, z = g63.read(k)
            z = z[:, 0]
            wet = z != DRY
            if var == "zeta":
                vals = z
            elif var == "depth":
                vals = z + mesh.dp
            elif var == "bowl_err":
                ex = np.array([gen_cases.bowl_exact(xi, yi, t)[0] for xi, yi in zip(mesh.x, mesh.y)])
                vals = z - (ex - mesh.dp)
                wet &= ex > fort15_params(run).get("h0", 1e-3)
            else:
                raise ValueError(var)
    vals = np.where(wet, vals, np.nan)
    tmask = ~wet[mesh.tri].all(axis=1)

    fig = Figure(figsize=(float(opts.get("w", 9.0)), float(opts.get("h", 6.0))), dpi=100)
    ax = fig.add_axes([0.08, 0.08, 0.76, 0.84])
    cax = fig.add_axes([0.87, 0.08, 0.025, 0.84])
    ax.set_facecolor("0.85")   # dry area shows grey
    finite = vals[np.isfinite(vals)]
    vmin = opts.get("vmin")
    vmax = opts.get("vmax")
    vmin = float(vmin) if vmin not in (None, "") else (float(finite.min()) if finite.size else 0.0)
    vmax = float(vmax) if vmax not in (None, "") else (float(finite.max()) if finite.size else 1.0)
    cmap = "viridis"
    if (var in ("zeta", "bowl_err") and opts.get("vmin") in (None, "") and opts.get("vmax") in (None, "")
            and vmin < 0 < vmax):
        a = max(abs(vmin), abs(vmax)) or 1e-30
        vmin, vmax, cmap = -a, a, "RdBu_r"
    elif var in ("zeta", "bowl_err") and opts.get("vmin") not in (None, "") and float(opts["vmin"]) < 0 < vmax:
        cmap = "RdBu_r"
    if vmax <= vmin:
        vmax = vmin + (abs(vmin) * 1e-6 or 1e-30)
    keep = mesh.tri[~tmask]
    if len(keep):
        # tripcolor's gouraud path ignores triangulation masks, so build a
        # triangulation of the wet triangles only.
        wet_tri = mtri.Triangulation(mesh.x, mesh.y, keep)
        pc = ax.tripcolor(wet_tri, np.nan_to_num(vals, nan=vmin), shading="gouraud",
                          cmap=cmap, vmin=vmin, vmax=vmax)
    else:
        pc = matplotlib.cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin, vmax), cmap=cmap)
    if opts.get("mesh") == "1":
        ax.triplot(tri, color="k", lw=0.15, alpha=0.5)
    if vec is not None and opts.get("arrows") == "1":
        _quiver(ax, mesh, vec, wet, opts)
    fig.colorbar(pc, cax=cax)
    if opts.get("xmin") not in (None, ""):
        x0, x1, y0, y1 = (float(opts[k]) for k in ("xmin", "xmax", "ymin", "ymax"))
    else:
        x0, x1, y0, y1 = mesh.x.min(), mesh.x.max(), mesh.y.min(), mesh.y.max()
    # widen the shorter side so 1 m in x and y have the same length on screen
    W, H = fig.get_size_inches()
    box_aspect = (0.84 * H) / (0.76 * W)          # height / width of the axes box
    cx, cy, w, h = (x0 + x1) / 2, (y0 + y1) / 2, max(x1 - x0, 1e-9), max(y1 - y0, 1e-9)
    if h / w > box_aspect:
        w = h / box_aspect
    else:
        h = w * box_aspect
    ax.set_xlim(cx - w / 2, cx + w / 2)
    ax.set_ylim(cy - h / 2, cy + h / 2)
    title = VARS[var]
    if t is not None:
        title += f"   t = {t:.1f} s ({t / 3600:.3f} h)"
    if finite.size:
        title += f"   [min {finite.min():.3e}, max {finite.max():.3e}]"
    ax.set_title(title, fontsize=10)
    ax.tick_params(labelsize=8)
    canvas = FigureCanvasAgg(fig)
    canvas.draw()
    # Report the axes box (fractions of the image, origin top-left) and the
    # data limits so the page can map mouse drags to zoom boxes.
    bb = ax.get_position()
    meta = {"box": [bb.x0, 1.0 - bb.y1, bb.x1, 1.0 - bb.y0],
            "xlim": list(ax.get_xlim()), "ylim": list(ax.get_ylim())}
    buf = io.BytesIO()
    canvas.print_png(buf)
    return buf.getvalue(), meta


def _quiver(ax, mesh, uv, wet, opts):
    x0, x1 = (float(opts["xmin"]), float(opts["xmax"])) if opts.get("xmin") else (mesh.x.min(), mesh.x.max())
    y0, y1 = (float(opts["ymin"]), float(opts["ymax"])) if opts.get("ymin") else (mesh.y.min(), mesh.y.max())
    sel = wet & (mesh.x >= x0) & (mesh.x <= x1) & (mesh.y >= y0) & (mesh.y <= y1)
    idx = np.flatnonzero(sel)
    if idx.size == 0:
        return
    # thin to roughly 30 x 30 arrows over the view
    cell = max(x1 - x0, y1 - y0) / 30.0
    keys = np.stack([np.floor(mesh.x[idx] / cell), np.floor(mesh.y[idx] / cell)], axis=1)
    _, first = np.unique(keys, axis=0, return_index=True)
    idx = idx[first]
    ax.quiver(mesh.x[idx], mesh.y[idx], uv[idx, 0], uv[idx, 1], color="k",
              width=0.002, alpha=0.8)


class LRU:
    def __init__(self, n=64):
        self.n, self.d, self.lock = n, collections.OrderedDict(), threading.Lock()

    def get(self, key):
        with self.lock:
            if key in self.d:
                self.d.move_to_end(key)
                return self.d[key]
        return None

    def put(self, key, val):
        with self.lock:
            self.d[key] = val
            self.d.move_to_end(key)
            while len(self.d) > self.n:
                self.d.popitem(last=False)


PNG_CACHE = LRU()


# --------------------------------------------------------------------------
# HTTP
# --------------------------------------------------------------------------

class Handler(BaseHTTPRequestHandler):
    runs: Runs = None
    server_version = "dgcg-monitor/1"

    def log_message(self, fmt, *args):   # quiet; errors still go to stderr
        pass

    def _send(self, body, ctype, status=HTTPStatus.OK, headers=None):
        self.send_response(status)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        for k, v in (headers or {}).items():
            self.send_header(k, v)
        self.end_headers()
        self.wfile.write(body)

    def _json(self, obj, status=HTTPStatus.OK):
        self._send(json.dumps(obj, allow_nan=False, default=str).encode(), "application/json", status)

    def _error(self, status, msg):
        self._json({"error": msg}, status)

    def do_GET(self):  # noqa: N802
        url = urllib.parse.urlsplit(self.path)
        q = {k: v[-1] for k, v in urllib.parse.parse_qs(url.query).items()}
        try:
            if url.path in ("/", "/index.html"):
                with open(PAGE, "rb") as f:
                    return self._send(f.read(), "text/html; charset=utf-8")
            if url.path == "/api/runs":
                found = self.runs.scan()
                out = []
                for name, path in found.items():
                    log = log_info(path, ntail=0)
                    proc = adcirc_process(path)
                    state = ("running" if proc else "finished" if log.get("finished")
                             else "aborted" if log.get("error") else "stopped" if log.get("exists")
                             else "not started")
                    out.append({"name": name, "state": state, "mtime": log.get("mtime")})
                return self._json(out)
            name = q.get("run")
            run = self.runs.path(name) if name else None
            if url.path.startswith(("/api/run", "/plot/")) and run is None:
                return self._error(HTTPStatus.NOT_FOUND, f"unknown run {name!r}")
            if url.path == "/api/run":
                return self._json(_clean(run_status(name, run)))
            if url.path == "/plot/mass.png":
                key = ("mass", run, _stamp(os.path.join(run, "dg_mass_balance.txt")), q.get("w"))
                png = PNG_CACHE.get(key)
                if png is None:
                    with PLOT_LOCK:
                        png = plot_mass(run, float(q.get("w", 9.0)))
                    PNG_CACHE.put(key, png)
                return self._send(png, "image/png")
            if url.path == "/plot/field.png":
                var = q.get("var", "zeta")
                if var not in VARS:
                    return self._error(HTTPStatus.BAD_REQUEST, f"unknown var {var!r}")
                k = int(q.get("k", -1))
                if var != "bathy":
                    g = get_output(run, "fort.64" if var == "speed" else "fort.63", 2 if var == "speed" else 1)
                    if not g.snaps:
                        return self._error(HTTPStatus.NOT_FOUND, "no snapshots yet")
                    k = k % len(g.snaps)
                data = {"bathy": "fort.14", "speed": "fort.64"}.get(var, "fort.63")
                key = ("field", run, _stamp(os.path.join(run, "fort.14")),
                       _stamp(os.path.join(run, data)), var, k,
                       tuple(sorted((a, b) for a, b in q.items() if a not in ("run", "var", "k", "_"))))
                hit = PNG_CACHE.get(key)
                if hit is None:
                    with PLOT_LOCK:
                        hit = plot_field(run, var, k, q)
                    PNG_CACHE.put(key, hit)
                png, meta = hit
                return self._send(png, "image/png", headers={"X-Plot-Meta": json.dumps(meta)})
            return self._error(HTTPStatus.NOT_FOUND, "not found")
        except (BrokenPipeError, ConnectionResetError):
            pass
        except Exception as e:  # noqa: BLE001
            import traceback
            traceback.print_exc()
            try:
                self._error(HTTPStatus.INTERNAL_SERVER_ERROR, f"{type(e).__name__}: {e}")
            except OSError:
                pass


def _clean(obj):
    """Replace NaN/inf (not valid JSON) with None."""
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, dict):
        return {k: _clean(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_clean(v) for v in obj]
    return obj


def lan_addresses():
    addrs = set()
    try:
        s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
        s.connect(("192.0.2.1", 9))   # TEST-NET address, no packet is sent
        addrs.add(s.getsockname()[0])
        s.close()
    except OSError:
        pass
    return sorted(addrs)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", nargs="+", default=[os.path.join(HERE, "runs")],
                    help="directories to search for runs (default: tests/dgcg/runs)")
    ap.add_argument("--host", default="0.0.0.0", help="bind address (default 0.0.0.0 = all interfaces)")
    ap.add_argument("--port", type=int, default=8000)
    a = ap.parse_args()
    Handler.runs = Runs(a.runs)
    srv = ThreadingHTTPServer((a.host, a.port), Handler)
    srv.daemon_threads = True
    sys.stdout.reconfigure(line_buffering=True)
    print(f"DG-CG monitor watching {', '.join(Handler.runs.roots)}")
    print(f"  http://localhost:{a.port}/")
    if a.host in ("0.0.0.0", ""):
        for ip in lan_addresses():
            print(f"  http://{ip}:{a.port}/   (from other machines on the LAN)")
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
