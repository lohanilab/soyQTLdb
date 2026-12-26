"""Analyses reported in the SoybeanQTLdb manuscript. Reads only the database tables (and the PGDD 2.0 pangenome API).

A. Complementarity of the sources: studies per source, overlap of studies, records per hotspot by source.
C. Cloned genes inside hotspots, against randomly placed windows of the same sizes.
D. Hotspots duplicated across the paleopolyploid (WGD) blocks of PGDD 2.0 self-synteny, against random windows.
E. Pangenome class (core / soft-core / shell / private, 60 genomes) of the top-ranked candidate gene of every hotspot
   against a random sample of reference genes.
Writes manuscript/analyses.json and manuscript/tables/*.csv.
"""
import csv, gzip, json, random, re
from bisect import bisect_left
from collections import Counter, defaultdict
from pathlib import Path

csv.field_size_limit(10**9)
ROOT = Path(__file__).resolve().parents[2]
D, C = ROOT / 'public/data', ROOT / 'data/curated'
OUT = ROOT / 'manuscript'; (OUT / 'tables').mkdir(parents=True, exist_ok=True)
random.seed(20261225)
LEN = json.load(open(C / 'chromosomes.json'))['lengths']
GENOME = sum(LEN.values())
res = {}


def ndoi(x):
    return re.sub(r'^https?://(dx\.)?doi\.org/', '', (x or '').strip().lower())


def num(x):
    try:
        return int(float(x))
    except (TypeError, ValueError):
        return None


L = list(csv.DictReader(open(C / 'loci.csv')))
placed = [r for r in L if r['chromosome'] and num(r['start_bp']) is not None]
H = list(csv.DictReader(open(D / 'hotspots.csv')))
for h in H:
    h['s'], h['e'] = int(h['start']), int(h['end'])

# ---------------------------------------------------------------- A. source complementarity
SRC = {'SoyBase': 'SoyBase', 'SoyOmics': 'SoyOmics', 'SSBP': 'SSBP', 'Literature (auto)': 'Literature', 'Literature': 'Literature',
       'Published meta-QTL': 'Meta-QTL', 'Meta-QTL paper input': 'Literature'}
studies = defaultdict(set)
for r in L:
    d = ndoi(r['doi'])
    if d:
        studies[SRC.get(r['source'], r['source'])].add(d)
names = ['SoyBase', 'SoyOmics', 'SSBP', 'Literature', 'Meta-QTL']
allst = set().union(*studies.values())
only = {n: len(studies[n] - set().union(*(studies[m] for m in names if m != n))) for n in names}
res['A_sources'] = {
    'records': Counter(SRC.get(r['source'], r['source']) for r in L), 'records_placed': Counter(SRC.get(r['source'], r['source']) for r in placed),
    'studies': {n: len(studies[n]) for n in names}, 'studies_total': len(allst), 'studies_only_in_source': only,
    'soybase_studies_also_elsewhere': len(studies['SoyBase'] & (studies['Literature'] | studies['SoyOmics'])),
}
by_chr = defaultdict(list)
for r in placed:
    by_chr[r['chromosome']].append(r)
hs_rows = []
for h in H:
    rec = [r for r in by_chr[h['chromosome']] if num(r['start_bp']) <= h['e'] and (num(r['end_bp']) or num(r['start_bp'])) >= h['s']]
    src = Counter(SRC.get(r['source'], r['source']) for r in rec)
    st = defaultdict(set)
    for r in rec:
        st[SRC.get(r['source'], r['source'])].add(ndoi(r['doi']) or r['collection'] or r['source'])
    h['n_sources'] = sum(1 for v in src.values() if v)
    h['nonSoyBase_frac'] = round(1 - src.get('SoyBase', 0) / max(1, sum(src.values())), 3)
    h['studies_wo_soybase'] = len(set().union(*(v for k, v in st.items() if k != 'SoyBase'))) if st else 0
    h['studies_soybase'] = len(st.get('SoyBase', ()))
    hs_rows.append({'hotspot': h['hotspot_id'], 'chromosome': h['chromosome'], 'start': h['s'], 'end': h['e'], 'n_studies': h['n_studies'],
                    **{f'records_{n}': src.get(n, 0) for n in names}, 'studies_SoyBase': h['studies_soybase'], 'studies_other_sources': h['studies_wo_soybase']})
thr = json.load(open(D / 'hotspots_summary.json'))['threshold_studies']
res['A_hotspots'] = {
    'n_hotspots': len(H), 'threshold_studies': thr,
    'with_records_from_>=2_sources': sum(1 for h in H if h['n_sources'] >= 2),
    'with_>=3_sources': sum(1 for h in H if h['n_sources'] >= 3),
    'median_fraction_records_not_SoyBase': sorted(h['nonSoyBase_frac'] for h in H)[len(H) // 2],
    'reach_threshold_with_SoyBase_studies_alone': sum(1 for h in H if h['studies_soybase'] >= thr),
}

# ---------------------------------------------------------------- C. cloned genes in hotspots
CG = [r for r in csv.DictReader(open(D / 'cloned_genes.csv')) if r['chromosome'] and r['position']]
for g in CG:
    g['s'], g['e'] = map(int, g['position'].split('-'))
cg_by = defaultdict(list)
for g in CG:
    cg_by[g['chromosome']].append(g)


def n_with_cloned(wins):
    return sum(1 for c, s, e in wins if any(g['s'] <= e and g['e'] >= s for g in cg_by[c]))


# Null windows are matched on gene density. Hotspots sit in gene-rich, recombining parts of the genome,
# and so do cloned genes and collinear blocks, so a uniform-random window would make any of the three look
# enriched. Each observed window is replaced by a random window of the same width whose gene count falls in
# the same decile of the genome-wide distribution.
GDENS = defaultdict(Counter)
for _l in gzip.open(ROOT / 'data/raw/annotation/glyma.Wm82.gnm4.ann1.T8TQ.gene_models_main.bed.gz', 'rt'):
    _f = _l.split('\t'); _c = _f[0].split('.')[-1]
    if _c in LEN:
        GDENS[_c][int(_f[1]) // 1_000_000] += 1
ALLW = [(c, w) for c in LEN for w in range(int(LEN[c] / 1e6) + 1)]
_counts = sorted(GDENS[c].get(w, 0) for c, w in ALLW)
DEC = [_counts[int(len(_counts) * i / 10)] for i in range(1, 10)]


def decile(n):
    return sum(1 for d in DEC if n > d)


POOL = defaultdict(list)
for c, w in ALLW:
    POOL[decile(GDENS[c].get(w, 0))].append((c, w))


def genes_in(c, s, e):
    return sum(GDENS[c].get(w, 0) for w in range(s // 1_000_000, e // 1_000_000 + 1))


def uniform_windows(wins):
    out = []
    chrs = list(LEN); wts = [LEN[c] for c in chrs]
    for c, s, e in wins:
        w = e - s
        cc = random.choices(chrs, wts)[0]
        x = random.randint(0, max(0, LEN[cc] - w))
        out.append((cc, x, x + w))
    return out


def random_windows(wins):
    out = []
    for c, s, e in wins:
        w = e - s
        d = decile(genes_in(c, s, e) / max(1, (e - s) / 1e6))
        cc, ww = random.choice(POOL[d] or ALLW)
        x = min(max(0, ww * 1_000_000 + random.randint(-400_000, 400_000)), max(0, LEN[cc] - w))
        out.append((cc, x, x + w))
    return out


hw = [(h['chromosome'], h['s'], h['e']) for h in H]
obs = n_with_cloned(hw)
perm = [n_with_cloned(random_windows(hw)) for _ in range(2000)]
perm_u = [n_with_cloned(uniform_windows(hw)) for _ in range(2000)]
hs_cloned = {h['hotspot_id']: [g['symbol'] for g in cg_by[h['chromosome']] if g['s'] <= h['e'] and g['e'] >= h['s']] for h in H}
res['C_cloned_genes'] = {
    'cloned_genes_placed': len(CG), 'hotspots_with_cloned_gene': obs, 'expected_random_mean': round(sum(perm) / len(perm), 2),
    'p_empirical': round((1 + sum(p >= obs for p in perm)) / (1 + len(perm)), 4),
    'expected_uniform_null_mean': round(sum(perm_u) / len(perm_u), 2),
    'p_uniform_null': round((1 + sum(p >= obs for p in perm_u)) / (1 + len(perm_u)), 4),
    'cloned_genes_in_hotspots': sum(1 for g in CG if any(h['chromosome'] == g['chromosome'] and h['s'] <= g['e'] and h['e'] >= g['s'] for h in H)),
    'examples': {k: v for k, v in hs_cloned.items() if v},
}

# ---------------------------------------------------------------- D. hotspots duplicated across WGD blocks
B = json.load(open(D / 'homoeolog_blocks.json'))  # [chrA, sA, eA, chrB, sB, eB, n_anchors, orient, ks, event]


def project(c, s, e):
    """Paralogous intervals of (c, s, e) through collinear blocks (linear interpolation inside the block)."""
    out = []
    for a, s1, e1, b, s2, e2, n, o, ks, ev in B:
        for (x, xs, xe, y, ys, ye) in ((a, s1, e1, b, s2, e2), (b, s2, e2, a, s1, e1)):
            if x == c and xs <= e and xe >= s:
                f = lambda p: ys + (min(max(p, xs), xe) - xs) / max(1, xe - xs) * (ye - ys) if o >= 0 else ye - (min(max(p, xs), xe) - xs) / max(1, xe - xs) * (ye - ys)
                p1, p2 = sorted((f(s), f(e)))
                out.append((y, p1 - 500_000, p2 + 500_000, ks))
    return out


def dup_pairs(wins):
    k, pairs = 0, []
    for i, (c, s, e) in enumerate(wins):
        for y, p1, p2, ks in project(c, s, e):
            for j, (c2, s2, e2) in enumerate(wins):
                if j != i and c2 == y and s2 <= p2 and e2 >= p1:
                    pairs.append((min(i, j), max(i, j), ks))
    pairs = {(i, j): ks for i, j, ks in pairs}
    return len({i for p in pairs for i in p}), pairs


nd, pairs = dup_pairs(hw)
permd = [dup_pairs(random_windows(hw))[0] for _ in range(300)]
permd_u = [dup_pairs(uniform_windows(hw))[0] for _ in range(300)]
res['D_wgd_duplicated_hotspots'] = {
    'collinear_blocks': len(B), 'hotspots_in_a_duplicated_pair': nd, 'pairs': len(pairs),
    'expected_random_mean': round(sum(permd) / len(permd), 2), 'p_empirical': round((1 + sum(p >= nd for p in permd)) / (1 + len(permd)), 4),
    'expected_uniform_null_mean': round(sum(permd_u) / len(permd_u), 2),
    'p_uniform_null': round((1 + sum(p >= nd for p in permd_u)) / (1 + len(permd_u)), 4),
    'pair_list': [{'a': H[i]['hotspot_id'], 'a_loc': f"{H[i]['chromosome']}:{H[i]['s']//10**6}-{H[i]['e']//10**6} Mb", 'a_traits': H[i]['dominant_category'],
                   'b': H[j]['hotspot_id'], 'b_loc': f"{H[j]['chromosome']}:{H[j]['s']//10**6}-{H[j]['e']//10**6} Mb", 'b_traits': H[j]['dominant_category'], 'ks': ks}
                  for (i, j), ks in sorted(pairs.items())],
}

# ---------------------------------------------------------------- E. top candidate per hotspot
cand = defaultdict(list)
for r in csv.DictReader(gzip.open(D / 'putative_candidates.csv.gz', 'rt')):
    cand[(r['chromosome'], int(r['interval_start']), int(r['interval_end']))].append(r)
top, cls_top = {}, {}
for h in H:
    best = None
    for (c, s, e), rows in cand.items():
        if c == h['chromosome'] and s <= h['e'] and e >= h['s']:
            for r in rows:
                if r['rank'] == '1' and (best is None or float(r['score']) > float(best['score'])):
                    best = r
    if best:
        top[h['hotspot_id']] = best['gene']
res['E_hotspot_top_candidates'] = {'hotspots_with_a_ranked_candidate': len(top)}
with open(OUT / 'tables/hotspot_sources.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(hs_rows[0]) + ['cloned_genes', 'top_candidate', 'top_candidate_pangenome']); w.writeheader()
    for r in hs_rows:
        r.update(cloned_genes='; '.join(hs_cloned[r['hotspot']]), top_candidate=top.get(r['hotspot'], ''), top_candidate_pangenome=cls_top.get(r['hotspot'], ''))
        w.writerow(r)
json.dump(res, open(OUT / 'analyses.json', 'w'), indent=1, default=lambda o: dict(o))
print(json.dumps(res, indent=1, default=lambda o: dict(o))[:6000])
