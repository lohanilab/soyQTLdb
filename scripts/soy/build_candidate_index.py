import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
"""Reported candidate genes, keyed by Wm82.a4 gene id (Glyma.NNGnnnnnn), for the expression views
(public/data/expression/candidates.json). Run after build_expression.py and whenever
candidate_genes.csv changes.

Only exact Glyma identifiers present in the Wm82.a4 expression atlas are indexed.
The final entry field is reserved for compatibility and stays zero.
"""
import csv, json, re, pathlib, collections

ROOT = pathlib.Path(__file__).resolve().parents[2]
D = ROOT / 'public/data'
known = set()
for f in (D / 'expression').glob('Gm[0-9][0-9].json'):
    known.update(r[0] for r in json.loads(f.read_text()))

out = collections.defaultdict(list)
stats = collections.Counter()
for r in csv.DictReader(open(D / 'candidate_genes.csv', newline='', encoding='utf-8')):
    for g in re.findall(r'Glyma\.\d{2}G\d{6}', r['gene']):
        stats['ids'] += 1
        if g not in known:
            stats['absent_from_atlas'] += 1
            continue
        entry = [r['trait'], r['qtl_name'], r['reference'], r['doi'], r['id'], 0]
        if entry not in out[g]:
            out[g].append(entry)

summary = dict(stats, genes=len(out))
(D / 'expression/candidates.json').write_text(json.dumps({'genes': out, 'summary': summary}, separators=(',', ':')))
print(summary)
