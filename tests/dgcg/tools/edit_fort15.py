#!/usr/bin/env python3
"""Set fort.15 values by the tag in their trailing comment.

    python3 tools/edit_fort15.py fort.15 IM=511114 DTDP=10 "NOUTGE=1 0 15 360"

Each TAG must match exactly one line containing "! TAG" (followed by space, comma
or end of line). The whole value part of that line is replaced and the comment
kept. Does not add or remove lines (e.g. NTIF blocks, met lines for NWS=0).
"""
import re, sys

path = sys.argv[1]
L = open(path).read().split('\n')
for arg in sys.argv[2:]:
    tag, new = arg.split('=', 1)
    hits = [i for i, l in enumerate(L) if re.search(r'!\s*' + re.escape(tag) + r'(\s|,|$)', l)]
    assert len(hits) == 1, (path, tag, hits)
    i = hits[0]
    L[i] = new + '\t ! ' + L[i].split('!', 1)[1].strip()
open(path, 'w').write('\n'.join(L))
