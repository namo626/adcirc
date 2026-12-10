#!/usr/bin/env python3
"""Tabulate resonant_gulf runs against the exact solution, with convergence orders.

    python3 tools/gulf_table.py runs/gulf_fe_all_dx* runs/gulf_gwce_dx*

Runs are grouped by name with the "_dx<N>" suffix removed and sorted by dx
(coarse to fine). The order column is log2 of the ratio of successive rms zeta
errors divided by log2 of the dx ratio. Runs that did not finish are listed
as failed.
"""
import os
import re
import sys
import math

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import analyze  # noqa: E402


def main():
    groups = {}
    for run in sys.argv[1:]:
        m = re.match(r"(.*)_dx(\d+(?:\.\d+)?)$", os.path.basename(run.rstrip("/")))
        if not m:
            continue
        groups.setdefault(m.group(1), []).append((float(m.group(2)), run))
    print(f"{'run':16s} {'dx km':>6s} {'head amp':>9s} {'head ph':>8s} {'zeta rms':>10s} "
          f"{'order':>6s} {'u rms':>10s} {'v rms':>9s}")
    for name, runs in groups.items():
        prev = None
        for dx, run in sorted(runs, reverse=True):
            if not analyze.finished(run):
                print(f"{name:16s} {dx / 1000:6g}  failed")
                prev = None
                continue
            _, x, _, _ = analyze.read_fort14(os.path.join(run, "fort.14"))
            e = analyze.gulf_errors(run, x)
            order = ""
            if prev:
                order = f"{math.log(prev[1] / e['z_rms']) / math.log(prev[0] / dx):6.2f}"
            print(f"{name:16s} {dx / 1000:6g} {e['head_ratio']:9.4f} {e['head_phase']:+8.2f} "
                  f"{e['z_rms']:10.3e} {order:>6s} {e['u_rms']:10.3e} {e['v_rms']:9.2e}")
            prev = (dx, e["z_rms"])


if __name__ == "__main__":
    main()
