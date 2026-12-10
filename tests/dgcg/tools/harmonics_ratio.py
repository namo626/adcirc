#!/usr/bin/env python3
"""Regional median M2/K1 amplitude ratio and phase difference of two fort.53.

    python3 tools/harmonics_ratio.py cases/katrina/fort.14 runs/tide_dg runs/tide_gwce

Regions are boxes on the Katrina (western North Atlantic) mesh.
"""
import sys
import numpy as np
def read53(path):
    f = open(path)
    nf = int(f.readline())
    names = [f.readline().split()[3] for _ in range(nf)]
    nn = int(f.readline())
    A = np.zeros((nn, nf)); P = np.zeros((nn, nf))
    for i in range(nn):
        f.readline()
        for k in range(nf):
            a, p = f.readline().split()
            A[i, k], P[i, k] = float(a), float(p)
    return names, A, P


f14, a, b = sys.argv[1:4]
L = open(f14).read().split('\n'); nn = int(L[1].split()[1])
xyz = np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + nn]])
x, y, d = xyz.T
names, Aa, Pa = read53(a + '/fort.53'); _, Ab, Pb = read53(b + '/fort.53')
regions = {
    'Gulf of Maine >100 m': (x > -71.5) & (x < -65.5) & (y > 41.5) & (y < 44.5) & (d > 100),
    'Bay of Fundy': (x > -67) & (x < -63.5) & (y > 44.5) & (y < 46),
    'Mid-Atlantic shelf <100 m': (x > -76) & (x < -70) & (y > 35) & (y < 41) & (d < 100),
    'deep Atlantic >3000 m': (d > 3000) & (x > -75),
    'Gulf of Mexico >1000 m': (d > 1000) & (x < -82) & (y > 20),
}
for con in ('M2', 'K1'):
    k = names.index(con)
    print(f'{con}: {a.split("/")[-1]} / {b.split("/")[-1]}')
    for n, m in regions.items():
        m = m & (Ab[:, k] > 0.02)
        r = Aa[m, k] / Ab[m, k]
        dp = (Pa[m, k] - Pb[m, k] + 180) % 360 - 180
        print(f'   {n:28s} n={m.sum():4d} amp ratio {np.median(r):.3f}  phase diff {np.median(dp):+6.1f} deg')
