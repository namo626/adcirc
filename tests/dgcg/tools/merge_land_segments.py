#!/usr/bin/env python3
"""Merge land boundary segments of a fort.14 that are joined end to end.

    python3 tools/merge_land_segments.py fort.14            # report only
    python3 tools/merge_land_segments.py fort.14 --write    # rewrite in place

When one segment's last node is the next segment's first node (same IBTYPE),
ADCIRC gives the shared node a one-sided normal from whichever segment it
reads last. The no-normal-flow condition then blocks only one of the node's two
boundary edges, which excites a growing local mode, and adcprep's segment order
makes serial and MPI differ there (seen in GWCE too; testsuite Irene mesh).
Merging such segments into one fixes both. Only IBTYPE 0, 1, 10, 11, 20, 21
are merged; closed loops are left alone. Open boundaries are not touched.
"""
import argparse

MERGEABLE = {0, 1, 10, 11, 20, 21}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fort14")
    ap.add_argument("--write", action="store_true", help="rewrite the file in place")
    a = ap.parse_args()
    L = open(a.fort14).read().split("\n")
    ne, nn = map(int, L[1].split()[:2])
    i = 2 + ne + nn
    nope = int(L[i].split()[0]); i += 2
    for _ in range(nope):
        i += 1 + int(L[i].split()[0])
    nb_line = i
    nb = int(L[i].split()[0]); i += 2
    segs = []
    for _ in range(nb):
        t = L[i].split()
        n, ib = int(t[0]), int(t[1])
        if ib not in MERGEABLE and ib not in (2, 12, 22, 52):
            raise SystemExit(f"IBTYPE {ib} has extra columns; not handled by this tool")
        segs.append((ib, [int(L[i + 1 + k].split()[0]) for k in range(n)]))
        i += 1 + n
    tail = L[i:]
    nmerge = 0
    merged = True
    while merged:
        merged = False
        for p in range(len(segs)):
            ib, s = segs[p]
            if ib not in MERGEABLE or s[0] == s[-1]:
                continue
            for q in range(len(segs)):
                ib2, s2 = segs[q]
                if q != p and ib2 == ib and s2[0] == s[-1] and s2[0] != s2[-1]:
                    print(f"merge: segment ending at node {s[-1]} + segment starting there "
                          f"(IBTYPE {ib}, {len(s)} + {len(s2)} nodes)")
                    segs[p] = (ib, s + s2[1:])
                    del segs[q]
                    merged = True
                    nmerge += 1
                    break
            if merged:
                break
    print(f"{nmerge} junction(s) merged; {nb} -> {len(segs)} land segments")
    if a.write and nmerge:
        out = L[:nb_line] + [f"{len(segs)} ! NBOU", f"{sum(len(s) for _, s in segs)} ! NVEL"]
        for ib, s in segs:
            out.append(f"{len(s)} {ib}")
            out += [str(n) for n in s]
        open(a.fort14, "w").write("\n".join(out + tail))
        print("wrote", a.fort14)


if __name__ == "__main__":
    main()
