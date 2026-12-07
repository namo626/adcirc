#!/usr/bin/env python3
"""Compare the global ASCII fort.63/fort.64 of two runs of the same case,
typically a parallel run against the serial one.

    python3 tests/dgcg/compare_runs.py SERIAL_RUN PARALLEL_RUN

For each output, prints the max difference over all records (where both runs
are wet), the first record where it exceeds --tol, and the number of nodes
whose wet/dry status (-99999 in fort.63) differs. If the second run has a
partmesh.txt, it also reports whether the worst nodes lie on a subdomain
boundary (a node of an element whose nodes are in different subdomains).
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analyze import read_ascii_global  # noqa: E402

DRY = -99999.0


def interface_nodes(run):
    part_path = os.path.join(run, "partmesh.txt")
    if not os.path.exists(part_path):
        return None
    part = [int(l) for l in open(part_path) if l.strip()]
    iface = set()
    with open(os.path.join(run, "fort.14")) as f:
        f.readline()
        ne, npn = map(int, f.readline().split()[:2])
        for _ in range(npn):
            f.readline()
        for _ in range(ne):
            p = f.readline().split()
            nodes = [int(v) for v in p[2:5]]
            if len({part[n - 1] for n in nodes}) > 1:
                iface.update(nodes)
    return iface


def compare(a_run, b_run, name, ncol, tol, iface):
    pa = os.path.join(a_run, name)
    pb = os.path.join(b_run, name)
    if not (os.path.exists(pa) and os.path.exists(pb)):
        print(f"  {name}: missing")
        return
    worst = (0.0, None, None)  # diff, time, node
    first = None
    nrec = 0
    max_wd = (0, None)
    for (ta, _, va), (tb, _, vb) in zip(read_ascii_global(pa, ncol),
                                         read_ascii_global(pb, ncol)):
        nrec += 1
        if abs(ta - tb) > 1e-6 * max(1.0, abs(ta)):
            print(f"  {name}: record {nrec} times differ ({ta} vs {tb})")
            return
        nwd = 0
        for n, (xa, xb) in enumerate(zip(va, vb), start=1):
            dry_a = xa[0] == DRY
            dry_b = xb[0] == DRY
            if dry_a != dry_b:
                nwd += 1
                continue
            if dry_a:
                continue
            d = max(abs(u - v) for u, v in zip(xa, xb))
            if d > worst[0]:
                worst = (d, ta, n)
            if first is None and d > tol:
                first = (ta, n, d)
        if nwd > max_wd[0]:
            max_wd = (nwd, ta)
    msg = f"  {name}: {nrec} records, max |diff| {worst[0]:.3e}"
    if worst[2] is not None:
        where = ""
        if iface is not None:
            where = " (subdomain boundary)" if worst[2] in iface else " (interior)"
        msg += f" at t={worst[1] / 3600:.3f} h node {worst[2]}{where}"
    print(msg)
    if first is not None:
        where = ""
        if iface is not None:
            where = " (subdomain boundary)" if first[1] in iface else " (interior)"
        print(f"    first > {tol:g}: t={first[0] / 3600:.3f} h node {first[1]}{where}, |diff| {first[2]:.3e}")
    if ncol == 1:
        print(f"    wet/dry mismatch: max {max_wd[0]} nodes"
              + (f" at t={max_wd[1] / 3600:.3f} h" if max_wd[0] else ""))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--tol", type=float, default=1e-6,
                    help="report the first record with |diff| above this (default 1e-6)")
    args = ap.parse_args()
    iface = interface_nodes(args.b)
    print(f"{args.a} vs {args.b}"
          + (f"  ({len(iface)} subdomain-boundary nodes)" if iface is not None else ""))
    compare(args.a, args.b, "fort.63", 1, args.tol, iface)
    compare(args.a, args.b, "fort.64", 2, args.tol, iface)


if __name__ == "__main__":
    main()
