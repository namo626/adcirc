#!/usr/bin/env python3
"""prep.py CASE_DIR RUN_DIR IM DT [RNDAY]: copy a case and set IM/DT/RNDAY in fort.15."""
import re, sys, shutil, pathlib
src, dst, im, dt = sys.argv[1:5]
rnday = sys.argv[5] if len(sys.argv) > 5 else None
src, dst = pathlib.Path(src), pathlib.Path(dst)
if dst.exists():
    shutil.rmtree(dst)
dst.mkdir(parents=True)
for f in src.iterdir():
    if f.name.startswith('fort.') and f.name != 'fort.15':
        shutil.copy(f, dst / f.name)
lines = (src / 'fort.15').read_text().splitlines(keepends=True)
done = set()
for i, l in enumerate(lines):
    head, sep, com = l.partition('!')
    tag = com.strip().split()[0].upper() if com.strip() else ''

    def setv(v, key):
        lines[i] = re.sub(r'^(\s*)\S+', lambda m: m.group(1) + v, l, count=1)
        done.add(key)

    if tag == 'IM' and 'IM' not in done:
        setv(im, 'IM')
    elif tag in ('DT', 'DTDP') and 'DT' not in done:
        setv(dt, 'DT')
    elif tag == 'RNDAY' and rnday and 'RNDAY' not in done:
        setv(rnday, 'RNDAY')
need = {'IM', 'DT'} | ({'RNDAY'} if rnday else set())
assert need <= done, (need - done)
(dst / 'fort.15').write_text(''.join(lines))
