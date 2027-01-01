"""Reduce machine-extracted literature rows (literature_auto.csv) to reportable loci.

Rules (all recorded in the note field):
  * a row is kept when it passes a significance test it reports: LOD >= 2.5, or P <= 1e-4 (GWAS / association),
    or it is a named QTL in a table of <= 500 rows that reports no statistic;
  * sheets of epistatic interaction pairs, gene lists and tables > 500 rows without any statistic are dropped;
  * GWAS rows are clumped: one lead SNP (smallest P) per paper, trait and chromosome within 500 kb;
  * papers that already contribute records from a curated source (SoyBase, SoyOmics, spreadsheet, meta-QTL inputs)
    are skipped, so a study is never counted twice.
Writes data/curated/literature_auto_filtered.csv and prints a summary.
"""
import csv, os, re, math
from collections import Counter, defaultdict
csv.field_size_limit(10**9)
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
C = os.path.join(ROOT, 'data', 'curated')


def f(x):
    try:
        v = float(str(x).replace(',', ''))
        return v if math.isfinite(v) else None
    except Exception:
        return None


curated_dois = set()
for r in csv.DictReader(open(os.path.join(C, 'loci.csv'))):
    if r['source'] != 'Literature (auto)' and r['doi']:
        curated_dois.add(r['doi'].lower().replace('https://doi.org/', ''))

tables = defaultdict(list)
for r in csv.DictReader(open(os.path.join(C, 'literature_auto.csv'))):
    key = (r['doi'], r['evidence_locator'].rsplit(' row', 1)[0])
    tables[key].append(r)

out, why = [], Counter()
for (doi, loc), rows in tables.items():
    d = doi.lower().replace('https://doi.org/', '')
    if d and d in curated_dois:
        why['paper already curated'] += len(rows); continue
    if re.search(r'interaction|epista|qtl.?x.?qtl|gene.?list|genes_in|candidate.?gene', loc, re.I):
        why['interaction / gene-list sheet'] += len(rows); continue
    has_stat = any(f(r['lod']) is not None or f(r['p_value']) is not None for r in rows)
    if not has_stat and len(rows) > 500:
        why['large table without statistics'] += len(rows); continue
    keep = []
    for r in rows:
        lod, p = f(r['lod']), f(r['p_value'])
        if p is not None and p > 1 and p < 100:  # a -log10(P) column read as P
            p = 10 ** -p
            r['p_value'] = f'{p:.3g}'
        if lod is not None and lod >= 2.5:
            keep.append(r)
        elif p is not None and 0 < p <= 1e-4:
            keep.append(r)
        elif not has_stat and r['record_type'] == 'QTL' and r['locus_name'] and len(rows) <= 500:
            keep.append(r)
        else:
            why['below threshold / no locus name'] += 1
    # clump GWAS rows
    g = [r for r in keep if 'GWAS' in r['record_type'] or (f(r['p_value']) is not None and f(r['lod']) is None)]
    q = [r for r in keep if r not in g]
    groups = defaultdict(list)
    for r in g:
        pos = f(r['peak_bp']) or f(r['start_bp']) or f(r['published_peak']) or f(r['published_start'])
        groups[(r['trait_original'] or r['trait'], r['chromosome'] or r['published_chromosome'])].append((pos, r))
    for k, lst in groups.items():
        lst.sort(key=lambda t: f(t[1]['p_value']) or 1)
        leads = []
        for pos, r in lst:
            if pos is not None and any(lp is not None and abs(pos - lp) <= 500_000 for lp, _ in leads):
                why['clumped into a lead SNP'] += 1; continue
            leads.append((pos, r))
        for _, r in leads:
            r['note'] = (r['note'] + '; ' if r['note'] else '') + 'lead SNP (clumped 500 kb)'
            q.append(r)
    out += q

# species check: the paper's title must name soybean (Glycine max / soja / soybean)
titles = {}
for r in csv.DictReader(open(os.path.join(ROOT, 'data', 'literature', 'candidates.tsv')), delimiter='\t'):
    if r['doi']:
        titles[r['doi'].lower().replace('https://doi.org/', '')] = r['title']
SOY = re.compile(r'soybean|soya|glycine', re.I)
# papers on another species whose title still names soybean (soybean cyst nematode in common bean)
OTHER = {r['doi'].lower() for r in csv.DictReader(open(os.path.join(C, 'other_species_papers.csv'))) if r['doi']}
merge, review = [], []
per_paper = Counter(r['doi'] for r in out if r['placement'] != 'not placed')
for r in out:
    t = titles.get(r['doi'].lower().replace('https://doi.org/', ''), '')
    lod, pve = f(r['lod']), f(r['pve'])
    bad = ('no trait' if not (r['trait_original'] or '').strip() else
           'implausible LOD' if lod is not None and lod > 200 else
           'implausible PVE' if pve is not None and pve > 100 else
           'paper gives > 300 placed rows' if per_paper[r['doi']] > 300 else '')
    if bad:
        r['note'] = (r['note'] + '; ' if r['note'] else '') + bad
        review.append(r)
    elif r['doi'].lower().replace('https://doi.org/', '') in OTHER:
        r['note'] = (r['note'] + '; ' if r['note'] else '') + 'paper on another species (other_species_papers.csv)'
        review.append(r)
    elif not SOY.search(t):
        r['note'] = (r['note'] + '; ' if r['note'] else '') + ('title does not name soybean' if t else 'title unknown')
        review.append(r)
    elif r['placement'] == 'not placed':
        review.append(r)
    else:
        r['note'] = (r['note'] + '; ' if r['note'] else '') + 'machine-extracted from the paper, not hand-checked'
        merge.append(r)
for name, rows in (('literature_auto_merge.csv', merge), ('literature_auto_review.csv', review)):
    with open(os.path.join(C, name), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(rows)
print(f'merge into database: {len(merge):,} loci from {len({r["doi"] for r in merge}):,} papers; for review: {len(review):,}')

with open(os.path.join(C, 'literature_auto_filtered.csv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
print(f'{sum(len(v) for v in tables.values()):,} rows -> {len(out):,} loci from {len({r["doi"] for r in out}):,} papers')
for k, v in why.most_common():
    print(f'  dropped {v:,}: {k}')
print(Counter(r['placement'].split(' (')[0] for r in out).most_common())
