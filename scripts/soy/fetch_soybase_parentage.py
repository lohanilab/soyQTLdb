"""Harvest the SoyBase parentage tables (A-Z and 0-9) into one TSV.

Each page is a static table of Individual, Female parent, Male parent, the full pedigree string,
synonyms and notes. It adds three things the pedigree workbook does not have: which parent was the
female, the synonyms that tie PI numbers to cultivar names, and lines the workbook never lists.

Writes data/raw/pedigree/soybase_parentage.tsv. Polite: one page at a time, a pause between.
"""
import html
import re
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

OUT = Path(__file__).resolve().parents[2] / 'data/raw/pedigree/soybase_parentage.tsv'
BASE = 'https://www.soybase.org/tools/parentage/group{}/'
GROUPS = ['0-9'] + [chr(c) for c in range(ord('a'), ord('z') + 1)]
UA = 'SoybeanQTLdb/1.0 (academic database; parentage harvest)'


def get(url: str) -> str:
    req = urllib.request.Request(url, headers={'User-Agent': UA})
    with urllib.request.urlopen(req, timeout=120) as r:
        return r.read().decode('utf-8', 'replace')


def cells(row: str) -> list:
    out = []
    for c in re.findall(r'<t[dh][^>]*>(.*?)</t[dh]>', row, re.S):
        t = html.unescape(re.sub(r'<[^>]+>', ' ', c))
        out.append(re.sub(r'\s+', ' ', t).strip())
    return out


rows, seen = [], set()
for g in GROUPS:
    url = BASE.format(g)
    try:
        page = get(url)
    except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError) as e:
        print(f'  {g}: could not fetch ({e})', file=sys.stderr)
        continue
    got = 0
    for table in re.findall(r'<table.*?</table>', page, re.S):
        trs = re.findall(r'<tr[^>]*>(.*?)</tr>', table, re.S)
        head = cells(trs[0]) if trs else []
        if not head or head[0].lower() != 'individual':
            continue
        for tr in trs[1:]:
            c = cells(tr)
            if len(c) < 3 or not c[0]:
                continue
            c += [''] * (6 - len(c))
            if c[0] in seen:
                continue
            seen.add(c[0])
            rows.append(c[:6])
            got += 1
    print(f'  {g}: {got} lines')
    time.sleep(1.5)

OUT.parent.mkdir(parents=True, exist_ok=True)
with open(OUT, 'w') as fh:
    fh.write('individual\tfemale_parent\tmale_parent\tpedigree\tsynonyms\tnotes\n')
    for r in rows:
        fh.write('\t'.join(x.replace('\t', ' ') for x in r) + '\n')
print(f'wrote {OUT} with {len(rows):,} lines')
