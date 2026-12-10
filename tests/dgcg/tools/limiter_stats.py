#!/usr/bin/env python3
"""Summarize dg_limiter_count.txt (ADCIRC_DG_LIMCOUNT=1) by region.

    python3 tools/limiter_stats.py runs/tide_limcount cases/katrina/fort.14

Regions are boxes on the Katrina mesh; "all elements" works for any mesh.
"""
import sys
import numpy as np

run, f14 = sys.argv[1], sys.argv[2]
C = np.loadtxt(run + '/dg_limiter_count.txt', comments='#')
frac, dev = C[:, 2], C[:, 3]
L = open(f14).read().split('\n'); ne, nn = map(int, L[1].split()[:2])
xyz = np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + nn]])
E = np.array([[int(v) for v in l.split()[2:5]] for l in L[2 + nn:2 + nn + ne]]) - 1
cx, cy = xyz[E, 0].mean(1), xyz[E, 1].mean(1); cd = xyz[E, 2].mean(1)
regions = {
    'all elements': np.ones(ne, bool),
    'Gulf of Maine >100 m': (cx > -71.5) & (cx < -65.5) & (cy > 41.5) & (cy < 44.5) & (cd > 100),
    'Gulf of Maine all': (cx > -71.5) & (cx < -63) & (cy > 41.5) & (cy < 46),
    'deep Atlantic >3000 m': (cd > 3000) & (cx > -75),
    'Gulf of Mexico >1000 m': (cd > 1000) & (cx < -82) & (cy > 20),
    'Mid-Atlantic shelf <100 m': (cx > -76) & (cx < -70) & (cy > 35) & (cy < 41) & (cd < 100),
}
print(f'{"region":28s} {"n":>5s} {"median frac":>11s} {"p90 frac":>9s} {"mean frac":>9s} {"median change (m)":>18s}')
for name, m in regions.items():
    if not m.any():
        continue
    print(f'{name:28s} {m.sum():5d} {np.median(frac[m]):11.3f} {np.percentile(frac[m], 90):9.3f}'
          f' {frac[m].mean():9.3f} {np.median(dev[m]):18.2e}')
