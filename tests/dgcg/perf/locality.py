"""locality.py fort.14 [...]: element-numbering locality of ADCIRC meshes.
For every interior edge, d = |el_in - el_ex| (element index distance). Prints
NE, median d, the fraction of edges with d > 64 and d > 4096 (neighbour data
likely in a different page / beyond L1-L2 reach for a streaming edge loop), and
the same for consecutive-edge jumps in element-loop edge order."""
import sys
import numpy as np

for path in sys.argv[1:]:
    with open(path) as f:
        f.readline()
        ne, npn = map(int, f.readline().split()[:2])
        for _ in range(npn):
            f.readline()
        el = np.loadtxt(f, max_rows=ne, usecols=(2, 3, 4), dtype=np.int64)
    eid = np.repeat(np.arange(ne), 3)
    a = el.reshape(-1)
    b = np.roll(el, -1, axis=1).reshape(-1)
    lo, hi = np.minimum(a, b), np.maximum(a, b)
    key = lo * (np.int64(1) << 32) + hi
    order = np.argsort(key, kind='stable')
    ks, es = key[order], eid[order]
    same = ks[1:] == ks[:-1]
    d = np.abs(es[1:][same] - es[:-1][same])
    print(f"{path}: NE {ne}  interior edges {d.size}  median |dEL| {np.median(d):.0f}  "
          f">64: {np.mean(d > 64):.3f}  >4096: {np.mean(d > 4096):.3f}  "
          f"node spread/elem median {np.median(el.max(1) - el.min(1)):.0f}")
