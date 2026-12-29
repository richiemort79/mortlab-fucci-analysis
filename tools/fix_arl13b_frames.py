#!/usr/bin/env python3
"""Put the real movie frames into the Arl13b-Fucci(SA) example table.

  python3 tools/fix_arl13b_frames.py original.csv corrected.csv

In the original table (as in the fucci_tools repository) the frames of movies xy06 to xy09 are one running count: the second
daughter carries on from the last frame of the first, past the 192 frames of the movie. Positions and intensities are right.
The true start of each track was found by matching its Ch2 and Ch3 intensities at the tracked positions to the original movie at
every possible start: one start fits each track (mean difference in log intensity 0.02-0.06; next best at least 0.6). xy10 needs no
change. Only the Frame column is altered."""
import re, sys

SHIFT = {('xy06', '5'): 36, ('xy06', '5a'): 35, ('xy06', '5b'): -103, ('xy07', '6'): 9, ('xy07', '6a'): 8, ('xy07', '6b'): -79,
         ('xy08', '7'): 33, ('xy08', '7a'): 32, ('xy08', '7b'): -46, ('xy09', '8'): 39, ('xy09', '8a'): 38, ('xy09', '8b'): -81}
raw = open(sys.argv[1], newline='').read()
end = '\r\n' if '\r\n' in raw else '\n'
lines = raw.split(end)
h = [c.strip('"') for c in lines[0].split(',')]
I, T, F = h.index('Image_ID'), h.index('Track'), h.index('Frame')
top = max(int(float(l.split(',')[F])) for l in lines[1:] if l and 'xy06' in l)
if top <= 192: sys.exit('already corrected')
for k in range(1, len(lines)):
    if not lines[k]: continue
    v = lines[k].split(','); s = SHIFT.get((re.search(r'xy\d+', v[I]).group(), v[T].strip('"')), 0)
    if s: v[F] = str(int(float(v[F])) + s); lines[k] = ','.join(v)
open(sys.argv[2], 'w', newline='').write(end.join(lines))
