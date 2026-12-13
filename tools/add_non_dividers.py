#!/usr/bin/env python3
"""Add cells that never divide to a simulator results table, as a test set for comparing dividing cells with cells not
seen to divide (Interpolated cycle › Around division).

  python3 tools/add_non_dividers.py examples/simulator/FucciSim_sa_20min_Results.csv \
      examples/simulator/FucciSim_sa_20min_nondividers_Results.csv --n 10

Each added cell is a founder track (named with a number only, no daughters) followed for the whole movie and red
throughout, as a G1-arrested Fucci(SA) cell: Cdt1 (red) near its G1 plateau, Geminin (green) near background, with the
same camera offset and noise as the simulator. Its path is made of chunks of the table's own daughter tracks taken at
least 6 h after birth, so it moves as cycling cells do away from division, without the burst that follows it.
"""
import csv, sys, random, math, collections

args = [a for a in sys.argv[1:] if not a.startswith('--')]
src, out = args[0], args[1]
N = int(sys.argv[sys.argv.index('--n') + 1]) if '--n' in sys.argv else 10
rnd = random.Random(7)
rows = list(csv.reader(open(src)))
h = rows[0]; ix = {k: i for i, k in enumerate(h)}
frames = sorted({int(r[ix['Frame']]) for r in rows[1:]})
F0, F1 = frames[0], frames[-1]
dt_min = float(h and rows[1][ix['Image_ID']].split('_')[2].replace('min', ''))
T = collections.OrderedDict()
for r in rows[1:]:
    T.setdefault(r[ix['Track']], []).append(r)
names = list(T)

# steps (dx, dy) from daughters' tracks at least 6 h after birth, in chunks of consecutive frames
late = int(round(6 * 60 / dt_min))
chunks = []
for n, tr in T.items():
    if not n[-1].isalpha():
        continue
    xy = [(float(r[ix['X']]), float(r[ix['Y']])) for r in tr]
    st = [(xy[i][0] - xy[i - 1][0], xy[i][1] - xy[i - 1][1]) for i in range(late + 1, len(xy))]
    if len(st) >= 6:
        chunks.append(st)
xs = [float(r[ix['X']]) for r in rows[1:]]; ys = [float(r[ix['Y']]) for r in rows[1:]]
x_lo, x_hi, y_lo, y_hi = min(xs), max(xs), min(ys), max(ys)

def meas(v, sd):   # camera offset 30 + signal, as the simulator's export (AMP 1000)
    return max(0.0, 30 + 1000 * v + rnd.gauss(0, sd))

first = max(int(n) for n in names if n.isdigit()) + 1
new = []
for k in range(N):
    name = str(first + k)
    x, y = rnd.uniform(x_lo, x_hi), rnd.uniform(y_lo, y_hi)
    steps = []
    while len(steps) < F1 - F0:
        c = rnd.choice(chunks); a = rnd.randrange(0, max(1, len(c) - 6)); steps += c[a:a + rnd.randint(6, 18)]
    red, green = rnd.uniform(0.8, 0.92), rnd.uniform(0.04, 0.08)   # this cell's own levels
    for i, f in enumerate(range(F0, F1 + 1)):
        if i:
            x += steps[i - 1][0]; y += steps[i - 1][1]
        new.append([None, rows[1][ix['Image_ID']], name, '1', str(f), str(round(x)), str(round(y)),
                    f'{meas(0, 7):.4f}', f'{meas(green, 14):.4f}', f'{meas(red, 45):.4f}', f'{800 + rnd.gauss(0, 30):.4f}'])

assert h[:11] == [' ', 'Image_ID', 'Track', 'Mother?', 'Frame', 'X', 'Y', 'Ch1_Mean', 'Ch2_Mean', 'Ch3_Mean', 'Ch4_Mean'], h
body = [r[:] for r in rows[1:]] + [r + [''] * (len(h) - len(r)) for r in new]
for i, r in enumerate(body):
    r[0] = str(i + 1)
with open(out, 'w', newline='') as f:
    csv.writer(f, lineterminator='\n').writerows([h] + body)
print(f'{out}: {len(T)} tracks + {N} non-dividing ({first}–{first + N - 1}), {F1 - F0 + 1} frames each')
