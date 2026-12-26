"""public/data/gene_expression_atlas.csv.gz: the per-chromosome expression JSON as one table for download."""
import csv, gzip, json, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[2]
E = ROOT / 'public/data/expression'
meta = json.loads((E / 'meta.json').read_text())
with gzip.open(ROOT / 'public/data/gene_expression_atlas.csv.gz', 'wt', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['gene', 'chromosome', 'start', 'end', 'strand', 'tau', 'peak_group', 'seed_preferential'] + [f'TPM {t}' for t in meta['tissues']])
    n = 0
    for c in [f'Gm{i:02d}' for i in range(1, 21)]:
        for r in json.loads((E / f'{c}.json').read_text()):
            w.writerow([r[0], c, r[1], r[2], r[3], r[4] / 100, meta['groups'][r[5]] if r[5] >= 0 else '', r[6]] + r[7:])
            n += 1
print(n, 'genes')
