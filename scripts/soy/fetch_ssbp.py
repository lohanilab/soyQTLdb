"""Download every mapped locus of SSBP (Liu et al. 2026 Mol Plant, doi:10.1016/j.molp.2026.04.001), politely.

Uses the site's own public endpoints (the ones its QTL page calls): getTraitSummary.php and get.QTL.table.php,
one trait at a time with a pause. Positions are on Wm82_NJAU gnm1 (verified from its gene table).
Writes data/raw/ssbp/traits.json and data/raw/ssbp/qtl.tsv.
"""
import json, os, re, time, urllib.parse, urllib.request
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
OUT = os.path.join(ROOT, 'data', 'raw', 'ssbp')
B = 'https://biotec2.njau.edu.cn/ssbp/'
UA = 'SoybeanQTLdb/1.0 (academic database; cites Liu et al. 2026)'


def get(path):
    for a in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(B + path, headers={'User-Agent': UA}), timeout=120) as r:
                return r.read().decode('utf-8', 'replace')
        except Exception:
            time.sleep(10 * (a + 1))
    return None


html = get('traitQtl.php')
traits = sorted(set(re.findall(r"showContent\('([A-Za-z][A-Za-z_0-9]*)'\)", html)) - {'discription'})
info, rows = {}, []
for t in traits:
    s = get('getTraitSummary.php?trait=' + urllib.parse.quote(t))
    try:
        info[t] = json.loads(s)
    except Exception:
        info[t] = {}
    strat = info[t].get('strategy') or 'meta'
    txt = get(f'get.QTL.table.php?trait={urllib.parse.quote(t)}&strategy={urllib.parse.quote(strat)}') or ''
    n = 0
    for line in txt.strip().split('\n'):
        f = line.split('\t')
        if len(f) >= 9 and f[1].startswith('rs:'):
            rows.append([t, strat] + f[1:10]); n += 1
    print(f'{t:14s} {strat:8s} {n:4d} loci', flush=True)
    time.sleep(1.5)
os.makedirs(OUT, exist_ok=True)
json.dump(info, open(os.path.join(OUT, 'traits.json'), 'w'), indent=1)
with open(os.path.join(OUT, 'qtl.tsv'), 'w') as fh:
    fh.write('trait\tstrategy\tlead_snp\talleles\tp\tfreq\tbeta\tse\tz\tregion\tpleiotropy\n')
    for r in rows:
        fh.write('\t'.join((r + [''] * 11)[:11]) + '\n')
print(len(traits), 'traits', len(rows), 'loci')
