#!/usr/bin/env python3
"""Compare an uninterrupted run (A) with a hot-started run (B).

    python3 tests/dgcg/compare_hotstart.py RUNDIR

RUNDIR comes from run_hotstart.sh and holds A/ and B/. Every fort.63/fort.64
record in B is matched by time to A and compared as printed text (bitwise for
the ASCII output). In dg_mass_balance.txt, rows are matched on the step and
the step, time, volume and n_wet columns are compared; dV and the cumulative
columns restart at the hot start. Exit status 0 if everything is identical.
"""
import os
import sys


def read_ascii(path, nnode=None):
    """Return ({time: [row tokens]}, nnode). B's file has no header after a hot start."""
    with open(path) as f:
        lines = f.read().split("\n")
    i = 0
    if len(lines) > 1 and "FileFmtVersion" in lines[1]:
        nnode = int(lines[1].split()[1])
        i = 2
    recs = {}
    while i < len(lines) and lines[i].strip():
        t = float(lines[i].split()[0])
        recs[t] = [lines[i + 1 + k].split()[1:] for k in range(nnode)]
        i += 1 + nnode
    return recs, nnode


def max_diff(ra, rb):
    return max(abs(float(x) - float(y)) for a, b in zip(ra, rb) for x, y in zip(a, b))


def mass_rows(path):
    rows = {}
    with open(path) as f:
        for line in f:
            s = line.split()
            if s and not s[0].startswith("#"):
                rows[int(s[0])] = s[:3] + s[-1:]
    return rows


def main(d):
    ok = True
    for name in ("fort.63", "fort.64"):
        a, n = read_ascii(os.path.join(d, "A", name))
        b, _ = read_ascii(os.path.join(d, "B", name), n)
        common = sorted(set(a) & set(b))
        if not common:
            print(f"{name}: no common records")
            ok = False
            continue
        same = all(a[t] == b[t] for t in common)
        dmax = 0.0 if same else max(max_diff(a[t], b[t]) for t in common)
        print(f"{name}: {len(b)} records in B, {len(common)} matched in A "
              f"(t = {common[0]:.1f}..{common[-1]:.1f} s), identical={same}, max|diff|={dmax:.3e}")
        ok &= same
    ma = os.path.join(d, "A", "dg_mass_balance.txt")
    mb = os.path.join(d, "B", "dg_mass_balance.txt")
    if os.path.exists(ma) and os.path.exists(mb):
        ra, rb = mass_rows(ma), mass_rows(mb)
        steps = sorted(set(ra) & set(rb))
        diff = [k for k in steps if ra[k] != rb[k]]
        span = f"{steps[0]}..{steps[-1]}" if steps else "-"
        print(f"dg_mass_balance.txt: {len(steps)} common steps ({span}), rows differing in "
              f"step/time/volume/n_wet: {len(diff)}" + (f", first at step {diff[0]}" if diff else ""))
        ok &= not diff
    print("RESULT:", "IDENTICAL" if ok else "DIFFERENT")
    return ok


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(0 if main(sys.argv[1]) else 1)
