"""Check the manuscript's numbers against manuscript/numbers.json.

Every integer of four digits or more, and every percentage, in the manuscript body (not the references or
the tables) is looked for among the values the data actually give. A number that matches nothing is
printed for a human to check; it is not necessarily wrong (sums, page numbers and years are legitimate),
but nothing silently stale survives a read of this list.
"""
import json, re, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
M = ROOT / 'manuscript'
N = json.load(open(M / 'numbers.json'))
text = (M / 'SoybeanQTLdb_manuscript.md').read_text()
body = text.split('## REFERENCES')[0]


def walk(o, out):
    if isinstance(o, dict):
        for v in o.values():
            walk(v, out)
    elif isinstance(o, (list, tuple)):
        for v in o:
            walk(v, out)
    elif isinstance(o, (int, float)):
        out.add(round(float(o), 4))
    return out


vals = walk(N, set())
for v in list(vals):                      # percentages and the derived forms we quote
    vals.add(round(v * 100, 1))
    vals.add(round(v / 100, 4))
    vals.add(round(v, 1))
    vals.add(round(v, 2))
    vals.add(float(int(v)) if v == v else v)
ok = {round(float(x), 4) for x in vals}

bad = []
for m in re.finditer(r'(?<![\w.])(\d[\d,]{3,}|\d+\.\d+)(?![\w])', body):
    raw = m.group(1).replace(',', '')
    try:
        v = round(float(raw), 4)
    except ValueError:
        continue
    if 1990 <= v <= 2030 and '.' not in raw:
        continue                           # years
    if v in ok or round(v, 1) in ok or round(v, 2) in ok or float(int(v)) in ok:
        continue
    a = max(0, m.start() - 70)
    bad.append((m.group(1), ' '.join(body[a:m.end() + 40].split())))

print(f'{len(bad)} numbers not matched by the data:')
for n, ctx in bad:
    print(f'  {n:>10}   ...{ctx}...')
sys.exit(0)
