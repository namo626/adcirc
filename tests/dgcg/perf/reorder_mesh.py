#!/usr/bin/env python3
"""reorder_mesh.py SRC_CASE DST_CASE MODE [SEED]: copy a case and renumber its
elements (fort.14 element table only; nodes, boundaries and nodal files are
unchanged). MODE: random (shuffle), morton (Z-order of the centroids),
hilbert (Hilbert order of the centroids). Used to measure how the DG edge
loops depend on element locality; results differ from the original numbering
by round-off (different summation order)."""
import random, shutil, sys, pathlib

src, dst, mode = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]), sys.argv[3]
seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
if dst.exists():
    shutil.rmtree(dst)
shutil.copytree(src, dst)
lines = (src / 'fort.14').read_text().splitlines(keepends=True)
ne, npn = map(int, lines[1].split()[:2])
xy = {}
for l in lines[2:2 + npn]:
    f = l.split()
    xy[int(f[0])] = (float(f[1]), float(f[2]))
elems = [l.split() for l in lines[2 + npn:2 + npn + ne]]
cent = [tuple(sum(xy[int(n)][k] for n in e[2:5]) / 3 for k in (0, 1)) for e in elems]
xs, ys = [c[0] for c in cent], [c[1] for c in cent]
x0, y0 = min(xs), min(ys)
span = max(max(xs) - x0, max(ys) - y0) or 1.0
B = 16
q = [(int((c[0] - x0) / span * (2**B - 1)), int((c[1] - y0) / span * (2**B - 1))) for c in cent]


def morton(x, y):
    k = 0
    for i in range(B):
        k |= ((x >> i) & 1) << (2 * i) | ((y >> i) & 1) << (2 * i + 1)
    return k


def hilbert(x, y):
    d, s = 0, 1 << (B - 1)
    while s > 0:
        rx = 1 if x & s else 0
        ry = 1 if y & s else 0
        d += s * s * ((3 * rx) ^ ry)
        if ry == 0:
            if rx == 1:
                x, y = s - 1 - x, s - 1 - y
            x, y = y, x
        s //= 2
    return d


idx = list(range(ne))
if mode == 'random':
    random.Random(seed).shuffle(idx)
elif mode == 'morton':
    idx.sort(key=lambda i: morton(*q[i]))
elif mode == 'hilbert':
    idx.sort(key=lambda i: hilbert(*q[i]))
else:
    sys.exit('mode must be random, morton or hilbert')
out = lines[:2 + npn]
for new, i in enumerate(idx, 1):
    e = elems[i]
    out.append(f"{new} {' '.join(e[1:])}\n")
out += lines[2 + npn + ne:]
(dst / 'fort.14').write_text(''.join(out))
