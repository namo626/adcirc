#!/usr/bin/env python3
"""Make a tide-only, 45-day fort.15 from the testsuite Katrina fort.15.

    python3 tools/katrina_tide_fort15.py SRC_FORT15 DEST_FORT15 IM DTDP
    python3 tools/katrina_tide_fort15.py orig/fort.15 run/fort.15 511114 10   # DG
    python3 tools/katrina_tide_fort15.py orig/fort.15 run/fort.15 511112 20   # GWCE

SRC is the unmodified testsuite file (NTIP=1, 8 TIF constituents, NWS=12).
Sets NWS=0 (removing the WTIMINC, NOUTW, NSTAW and NOUTGW lines, which ADCIRC
does not read when NWS=0), RNDY=45, hourly ASCII fort.63, and harmonic analysis
of global elevation (fort.53) over days 15-45 for Q1 O1 K1 N2 M2 S2 (P1 and K2
are dropped: not separable from K1 and S2 in 30 days).
"""
import re, sys

src, dest, im, dt = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
L = open(src).read().split('\n')


def find(tag):
    hits = [i for i, l in enumerate(L) if re.search(r'!\s*' + re.escape(tag) + r'(\s|,|$)', l)]
    assert len(hits) == 1, (tag, hits)
    return hits[0]


def setv(tag, val):
    i = find(tag)
    L[i] = val + '\t ! ' + L[i].split('!', 1)[1].strip()


hourly = int(round(3600 / dt))
setv('IM', im)
setv('NWS', '0')
setv('DTDP', f'{dt:g}')
setv('RNDY', '45')
setv('NOUTGE', f'1 0 45 {hourly}')
setv('NOUTGV', '0 0 0 0')
# NWS=0: ADCIRC does not read the met station / met global output lines
for tag in ('NOUTGW', 'NSTAW', 'NOUTW'):
    del L[find(tag)]
setv('THAS', f'15 45 {max(1, int(round(300 / dt)))} 0')   # sample every 300 s
setv('NHASE', '0 0 1 0')                                  # global elevation harmonics -> fort.53
# NWS=0: drop the WTIMINC line that follows REFTIM
i = find('REFTIM')
assert L[i + 1].strip() == '10800', L[i + 1]
del L[i + 1]
# harmonic analysis constituents: keep Q1 O1 K1 N2 M2 S2 (separable in 30 days)
i = find('NFREQ')
names = [L[i + 1 + 2 * k].strip() for k in range(8)]
assert names == ['Q1', 'O1', 'P1', 'K1', 'N2', 'M2', 'S2', 'K2'], names
blocks = [(L[i + 1 + 2 * k], L[i + 2 + 2 * k]) for k in range(8)]
keep = [b for b, n in zip(blocks, names) if n not in ('P1', 'K2')]
L[i] = f'{len(keep)}\t ! NFREQ'
L[i + 1:i + 17] = [x for b in keep for x in b]
open(dest, 'w').write('\n'.join(L))
