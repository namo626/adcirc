#!/usr/bin/env python3
"""Compare fort.53 harmonics of one or more runs with NOAA constants.

    python3 tools/harmonics_vs_noaa.py cases/katrina/fort.14 tools/noaa_harcon_katrina.json \\
        GWCE=runs/tide_gwce DG=runs/tide_dg

Uses the nearest mesh node to each station (distance printed in km) and prints
M2 and K1 amplitude [phase] tables with the median model/NOAA amplitude ratio.
Stations with an observed amplitude below 5 cm are skipped.
"""
import json, math, sys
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


f14, obsfile = sys.argv[1], sys.argv[2]
runs = [a.split('=', 1) for a in sys.argv[3:]]
L = open(f14).read().split('\n'); ne, nn = map(int, L[1].split()[:2])
xyz = np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + nn]])
obs = json.load(open(obsfile))
data = {name: read53(d + '/fort.53') for name, d in runs}
names = data[runs[0][0]][0]
R = 6371.0
lat0 = math.radians(35)


def nearest(lon, lat):
    dx = np.radians(xyz[:, 0] - lon) * np.cos(np.radians(lat)); dy = np.radians(xyz[:, 1] - lat)
    d = R * np.hypot(dx, dy); k = int(np.argmin(d)); return k, d[k]


for con in ('M2', 'K1'):
    kc = names.index(con)
    print(f'\n{con} amplitude (m) [phase GMT deg]; nearest node distance in km')
    hdr = f'{"station":22s} {"km":>5s} {"NOAA":>13s}' + ''.join(f' {n:>13s}' for n, _ in runs)
    print(hdr)
    rel = {n: [] for n, _ in runs}
    for sid, s in obs.items():
        if con not in s['cons']:
            continue
        a_o, p_o = s['cons'][con]
        if a_o < 0.05:
            continue  # amphidrome-scale signal: amplitude ratio not meaningful
        k, dist = nearest(s['lon'], s['lat'])
        row = f'{s["name"]:22s} {dist:5.0f} {a_o:6.3f} [{p_o:4.0f}]'
        for n, _ in runs:
            _, A, P = data[n]
            row += f' {A[k, kc]:6.3f} [{P[k, kc]:4.0f}]'
            rel[n].append(A[k, kc] / a_o)
        print(row)
    print(f'{"median model/NOAA":28s}' + ''.join(f' {np.median(v):13.3f}' for v in rel.values()))
