"""Soybean WGD paralogous blocks for the Circos view (public/data/homoeolog_blocks.json, wheat file name kept).

Input (PGDD 2.0, https://chibba.agtec.uga.edu/dotplot-app/assets/files/): Glyma.collinearity (MCScanX self-synteny of
Wm82.a4), Glyma.gff (gene positions), Glyma.collinearity.kaks (yn00 Ks per anchor pair).
Block = [chrA, startA, endA, chrB, startB, endB, anchors, orientation (+1/-1), median Ks, event]
event: 1 = Glycine WGD (median Ks < 0.3, ~13 Mya), 2 = early-legume WGD (0.3-1.0, ~59 Mya), 0 = older / unassigned.
Blocks with < 10 anchors are dropped.
"""
import json, re, statistics
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
P = ROOT / 'data/raw/pgdd'
pos = {}
for l in open(P / 'Glyma.gff'):
    c, g, s, e = l.split()[:4]
    pos[g] = (c, int(s), int(e))
ks = {}
for l in list(open(P / 'Glyma.kaks'))[1:]:
    f = l.split('\t')
    try:
        ks[(f[0], f[1])] = float(f[3])
    except ValueError:
        pass
blocks, cur = [], None
for l in open(P / 'Glyma.collinearity'):
    if l.startswith('## Alignment'):
        m = re.search(r'N=(\d+) (\S+)&(\S+) (plus|minus)', l)
        cur = {'n': int(m.group(1)), 'o': 1 if m.group(4) == 'plus' else -1, 'pairs': []}
        blocks.append(cur)
    elif cur and not l.startswith('#') and l.strip():
        f = l.split('\t')
        if len(f) >= 3:
            cur['pairs'].append((f[1].strip(), f[2].strip()))
out = []
for b in blocks:
    if b['n'] < 10:
        continue
    a = [pos[x] for x, _ in b['pairs'] if x in pos]
    c = [pos[y] for _, y in b['pairs'] if y in pos]
    if not a or not c:
        continue
    k = [ks[p] for p in b['pairs'] if p in ks and 0 < ks[p] < 5]
    mk = round(statistics.median(k), 3) if k else None
    ev = 0 if mk is None else (1 if mk < 0.3 else 2 if mk < 1.0 else 0)
    out.append([a[0][0], min(x[1] for x in a), max(x[2] for x in a), c[0][0], min(x[1] for x in c), max(x[2] for x in c),
                b['n'], b['o'], mk, ev])
json.dump(out, open(ROOT / 'public/data/homoeolog_blocks.json', 'w'), separators=(',', ':'))
from collections import Counter
print(len(out), 'blocks;', Counter(x[9] for x in out), 'anchors per event', {e: sum(x[6] for x in out if x[9] == e) for e in (0, 1, 2)})
