#!/usr/bin/env python3
"""Make the three chick example tables in examples/ from the original Fucci_Tools tables of Sudderick et al. 2026
(doi 10.1371/journal.pbio.3004036), which are kept locally in originals/ and are not in the repository:

  python3 tools/curate_chick.py && python3 tools/example_scripts.py

1. Corrections. No measurement is changed. Cell names here are those of the originals, then the new ones.
All three tables:
  - Ch1 and Ch3 swap places: the originals have hCdt1 (red) in Ch1 and the histone (cyan) in Ch3, this page expects cyan, green, red.
  - A frame recorded twice in a track keeps its first row; rows are renumbered.
df1_2a and df1_ca:
  - Cells were named by generation and family (1a, 2a, 3a = first, second, third generation of founder 1; 1b, 2b = founder 2).
    They get lineage names, where a cell's mother is its name less the last letter (1a, 1aa, 1aaa; 2a, 2aa).
df1_2a:
  - Founders 6 and 7 are one cell clicked twice, and so are 1h/1i (from frame 26) and 2h/2i. One copy is kept (6, 6a, 6aa); the
    third generation are true sisters and both stay (3h = 6aaa, 3i = 6aab, with 4h = 6aaaa, 4i = 6aaba).
df1_ca:
  - 3 and 1c are one cell: Geminin rises straight through the change of name at frame 37. Both become founder 3.
  - 2c holds two cycles: Geminin is lost, with the cell dividing, at frame 192. It becomes 3a (to 191) and 3aa (from 192).
  - 16 and 18 are one mother clicked twice (frames 1-16). 18's later rows (17-21) are the start of its second daughter, 1t: with
    1t and 2t they become 16b and 16ba. 3t (frames 283-288) is still 2t: Geminin stays high, no division was seen.
  - Mother 17 is a single frame in G1, the first of 1s, whose birth was therefore not seen: 1s joins founder 17, 2s and 3s
    become 17a and 17aa.
  - 1i (frames 22-24) and 1j (32-34) move about 370 and 270 pixels in 20 min, through a point with no nucleus: the tracking moved
    to another cell. The point is left out and the cells from there on become founders 21 and 22, whose birth was not seen.
micromass:
  - Cells 17 and 19 (image 07) are cells 5 and 4 (image 01) again, and 18a runs onto 6a from frame 31: 17, 18 and 19 are left out.
  - Mothers 9 and 10 are the same cell with one daughter each, as are 11 and 12: 10a becomes 9b and 12a becomes 11b.
  - The first row of 10a (frame 91, before frame 5) belongs to its sister and is left out.

2. Complete_Cycle is added: 1 for a cell followed from birth to division, judged before any cells are left out. In the DF1 tables that
is a cell with a mother and a daughter. In the micromass, where only one generation was tracked, it is every daughter: each was
followed to its own division (the paper plots them as complete cycles).

3. Cells left out by rule (new names), with their descendants; a founder takes its whole family with it:
  - not fitted: the page's mean cycle explains less than 60% (R2 < 0.6) of the cell's red or green. Only complete cycles can be
    tested. The list (UNFIT) was read from the page with all the corrected tracks loaded and its default settings.
  - jump (DF1 only): the track moves more than 60 pixels (40 um) between two recorded frames, so it may have moved to another cell.
    Not applied to the micromass: tracks of these primary cells are noisier, and the rule would leave only 6 cycles.

4. Selection. The families left that hold a complete cycle are put in random order (fixed SEED) and taken whole until there are at
least TARGET complete cycles, as many as in the Arl13b example, or no families are left.

These are clean examples, chosen partly for looking typical. They are not a fair sample of the experiment: do not use them to estimate
averages or how variable the cells are.
"""
import csv, math, pathlib, random
root = pathlib.Path(__file__).resolve().parent.parent
SEED, TARGET = 1, 15
JUMP = {'df1_2a': 60, 'df1_ca': 60, 'micromass': math.inf}
SETS = {
    'df1_2a': ('Fucci 2A vs CA_181024_x20_2024_2A_Tracking Table_renamed (20.03.25).csv', 'DF1_H2B-Fucci2a_Results.csv'),
    'df1_ca': ('Fucci 2A vs CA_181024_x20_2024_CA_Tracking Table_renamed (20.03.25).csv', 'DF1_H1.0-FucciCA_Results.csv'),
    'micromass': ('Limb micromass_20 tracks_raw results table.csv', 'Limb_micromass_H1.0-FucciCA_Results.csv'),
}
UNFIT = {'df1_2a': '9aa', 'df1_ca': '2a 2aa 4a 5aa 10a 11aa 13aa 15aa 16a 20a 20aa', 'micromass': '2a 6a 11a 11b 14a 16a'}
# original name → new name, None to leave out, or a function of the frame. Others follow the generation rule (DF1) or keep their name
RENAME = {
    'df1_2a': {'7': None, '1i': None, '2i': None, '3i': '6aab', '4i': '6aaba'},
    'df1_ca': {
        '1c': '3', '2c': lambda f: '3a' if f < 192 else '3aa', '3c': '3aaa',
        '18': lambda f: None if f < 17 else '16b', '1t': '16b', '2t': '16ba', '3t': '16ba', '1s': '17', '2s': '17a', '3s': '17aa',
        '1i': lambda f: '7a' if f < 23 else None if f == 23 else '21', '2i': '21a', '3i': '21aa',
        '1j': lambda f: '8a' if f < 33 else None if f == 33 else '22', '2j': '22a', '3j': '22aa'},
    'micromass': {'10': None, '12': None, '10a': '9b', '12a': '11b', '17': None, '17a': None, '18': None, '18a': None, '19': None, '19a': None},
}
founder = lambda t: int(t.rstrip('ab'))


def correct(kind, src):
    with open(src, encoding='utf-8-sig', newline='') as f:
        rd = csv.reader(f); hdr = next(rd); rows = [r for r in rd if any(r)]
    I, T, M, F, R, C = (hdr.index(c) for c in ('Image_ID', 'Track', 'Mother?', 'Frame', 'Ch1_Mean', 'Ch3_Mean'))
    if kind == 'micromass':
        i = next(i for i, r in enumerate(rows) if r[T] == '10a')
        assert (rows[i][F], rows[i + 1][F]) == ('91', '5'); del rows[i]
    name, last = {}, None
    for r in rows:   # each DF1 founder is followed in the table by its own generations
        k = (r[I], r[T])
        if k in name: continue
        if r[T].isdigit(): last = r[T]
        name[k] = r[T] if r[T].isdigit() or kind == 'micromass' else last + 'a' * int(r[T][:-1])
    out, seen = [], set()
    for r in rows:
        n = RENAME[kind].get(r[T], name[(r[I], r[T])])
        if callable(n): n = n(int(r[F]))
        if n is None or (r[I], n, r[F]) in seen: continue
        seen.add((r[I], n, r[F])); r = r[:]
        r[T] = n; r[M] = '1' if n.isdigit() else '0'; r[R], r[C] = r[C], r[R]; out.append(r)
    return hdr, sorted(out, key=lambda r: (r[I], founder(r[T]), r[T], int(r[F])))


def select(kind, hdr, rows):
    iT, X, Y = (hdr.index(c) for c in ('Track', 'X', 'Y'))
    T = {}
    for r in rows: T.setdefault(r[iT], []).append(r)   # names are not repeated between the movies of a set
    mothers = {t[:-1] for t in T if not t.isdigit()}
    complete = {t for t in T if not t.isdigit() and (kind == 'micromass' or t in mothers)}
    why = {t: 'not fitted' for t in UNFIT[kind].split()}
    for t, R in T.items():
        step = max((math.hypot(int(b[X]) - int(a[X]), int(b[Y]) - int(a[Y])) for a, b in zip(R, R[1:])), default=0)
        if step > JUMP[kind]: why[t] = (why[t] + ', ' if t in why else '') + f'jump {step:.0f} px'
    left_out = lambda t: any(t[:n] in why for n in range(len(str(founder(t))), len(t) + 1))   # itself or an ancestor
    fam = {}
    for t in T:
        if not left_out(t): fam.setdefault(founder(t), []).append(t)
    fam = {f: ts for f, ts in fam.items() if complete & set(ts)}
    order = sorted(fam); random.Random(SEED).shuffle(order)
    keep, n = set(), 0
    for f in order:
        if n >= TARGET: break
        keep |= set(fam[f]); n += len(complete & set(fam[f]))
    print(f'{kind}: {len(T)} tracks, {len(complete)} complete\n   left out by rule: ' + ', '.join(f'{t} ({w})' for t, w in why.items()))
    print(f'   pool {len(fam)} families, {sum(len(complete & set(v)) for v in fam.values())} complete; '
          f'selected {len({founder(t) for t in keep})} families, {len(keep)} tracks, {n} complete: {sorted({founder(t) for t in keep})}')
    return hdr + ['Complete_Cycle'], [r + [str(int(r[iT] in complete))] for r in rows if r[iT] in keep]


for kind, (src, dst) in SETS.items():
    hdr, rows = select(kind, *correct(kind, root / 'originals' / src))
    for i, r in enumerate(rows, 1): r[0] = str(i)
    with open(root / 'examples' / dst, 'w', newline='') as f: csv.writer(f, lineterminator='\n').writerows([hdr] + rows)
