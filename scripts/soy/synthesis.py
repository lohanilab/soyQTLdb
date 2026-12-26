"""Synthesis across the harmonised records: what the whole corpus says about soybean trait architecture.

S1 Genome landscape. Gene density in 1-Mb windows separates the gene-poor pericentromeric half of each
   chromosome from the gene-rich arms. Where do QTL intervals, GWAS associations and meta-QTL fall?
   Biparental QTL are expected to pile up where recombination is suppressed; GWAS associations are not.
S2 Trait co-location. For every pair of trait categories, how many meta-QTL of one fall within CO_BP of a
   meta-QTL of the other. The null shuffles the trait labels over the observed meta-QTL positions, which
   holds the genomic landscape fixed: meta-QTL of every category concentrate in the same gene-rich,
   recombining parts of the genome, so a uniform-random null would call almost every pair co-located.
   Reports the pairs that co-locate more and less often than chance (BH-adjusted).
S3 The protein-oil antagonism. Seed protein and seed oil meta-QTL specifically, and whether the records
   underlying co-located pairs report effects in opposite directions.
S4 Duplicated meta-QTL. Pairs of meta-QTL for the same trait category that sit on paralogous blocks of the
   two soybean whole-genome duplications, against the same random null, split by Ks (Glycine vs legume WGD).
Writes manuscript/synthesis.json and manuscript/tables/{landscape,trait_colocation,wgd_metaqtl}.csv.
"""
import csv, gzip, json, math, random, re
from collections import Counter, defaultdict
from pathlib import Path

csv.field_size_limit(10**9)
ROOT = Path(__file__).resolve().parents[2]
C, D, M = ROOT / 'data/curated', ROOT / 'public/data', ROOT / 'manuscript'
(M / 'tables').mkdir(parents=True, exist_ok=True)
random.seed(20261225)
LEN = json.load(open(C / 'chromosomes.json'))['lengths']
CHR = sorted(LEN)
CO_BP = 500_000          # two meta-QTL co-locate when their peaks are this close
N_PERM = 2000
res = {}


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


# ---------------------------------------------------------------- gene density
dens = defaultdict(Counter)
ngene = 0
for l in gzip.open(ROOT / 'data/raw/annotation/glyma.Wm82.gnm4.ann1.T8TQ.gene_models_main.bed.gz', 'rt'):
    f = l.split('\t')
    c = f[0].split('.')[-1]
    if c in LEN:
        dens[c][int(f[1]) // 1_000_000] += 1
        ngene += 1
wins = [(c, w, dens[c].get(w, 0)) for c in CHR for w in range(int(LEN[c] / 1e6) + 1)]
cut = sorted(x[2] for x in wins)[len(wins) // 2]          # median gene count per Mb
poor = {(c, w) for c, w, n in wins if n <= cut}
res['S1_setup'] = {'genes': ngene, 'windows': len(wins), 'median_genes_per_Mb': cut,
                   'gene_poor_windows': len(poor), 'gene_poor_fraction': round(len(poor) / len(wins), 3)}


def frac_poor(items):
    """items: (chromosome, position) -> fraction falling in a gene-poor window."""
    k = sum(1 for c, p in items if (c, int(p) // 1_000_000) in poor)
    return k, len(items), round(k / max(1, len(items)), 3)


L = [r for r in csv.DictReader(open(C / 'loci.csv')) if r['chromosome'] in LEN and num(r['start_bp']) is not None]
qtl = [(r['chromosome'], (num(r['start_bp']) + (num(r['end_bp']) or num(r['start_bp']))) / 2) for r in L
       if r['record_type'] == 'QTL']
gwas = [(r['chromosome'], (num(r['start_bp']) + (num(r['end_bp']) or num(r['start_bp']))) / 2) for r in L
        if 'GWAS' in r['record_type']]
MQ = list(csv.DictReader(open(C / 'metaqtl_denovo.csv')))
mq = [(r['chromosome'], int(r['peak_bp'])) for r in MQ]
pubmq = []
for r in csv.DictReader(open(D / 'metaqtl.csv')):
    pi = (r['position_interval'] or '').split('-')
    if len(pi) == 2 and pi[0].strip().isdigit() and pi[1].strip().isdigit():
        pubmq.append((r['chromosome'], (int(pi[0]) + int(pi[1])) / 2))
CG = [(r['chromosome'], int(r['position'].split('-')[0])) for r in csv.DictReader(open(D / 'cloned_genes.csv'))
      if r['chromosome'] and r['position']]
gene_mid = [(c, w * 1_000_000) for c in CHR for w in range(int(LEN[c] / 1e6) + 1) for _ in range(dens[c].get(w, 0))]
res['S1_gene_poor_fraction'] = {
    'all genes': frac_poor(gene_mid), 'QTL (biparental)': frac_poor(qtl), 'GWAS associations': frac_poor(gwas),
    'meta-QTL (this study)': frac_poor(mq), 'published meta-QTL': frac_poor(pubmq), 'cloned genes': frac_poor(CG),
}
# width of QTL intervals inside vs outside gene-poor windows
wid = defaultdict(list)
for r in L:
    s, e = num(r['start_bp']), num(r['end_bp'])
    if r['record_type'] == 'QTL' and e and e > s:
        wid['gene-poor' if (r['chromosome'], int((s + e) / 2) // 1_000_000) in poor else 'gene-rich'].append((e - s) / 1e6)
res['S1_qtl_interval_Mb'] = {k: {'n': len(v), 'median': round(sorted(v)[len(v) // 2], 2)} for k, v in wid.items()}
with open(M / 'tables/landscape.csv', 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['chromosome', 'window_Mb', 'genes', 'gene_poor', 'qtl', 'gwas', 'metaqtl'])
    cq, cg_, cm = Counter((c, int(p) // 10**6) for c, p in qtl), Counter((c, int(p) // 10**6) for c, p in gwas), Counter((c, int(p) // 10**6) for c, p in mq)
    for c, wn, n in wins:
        w.writerow([c, wn, n, int((c, wn) in poor), cq[(c, wn)], cg_[(c, wn)], cm[(c, wn)]])

# ---------------------------------------------------------------- S2 trait co-location
cats = sorted({r['trait_category'] for r in MQ} - {'Other'})
by_cat = {k: [(r['chromosome'], int(r['peak_bp'])) for r in MQ if r['trait_category'] == k] for k in cats}
by_cat = {k: v for k, v in by_cat.items() if len(v) >= 10}
cats = sorted(by_cat)


def n_co(a, b):
    bb = defaultdict(list)
    for c, p in b:
        bb[c].append(p)
    for c in bb:
        bb[c].sort()
    k = 0
    for c, p in a:
        lst = bb.get(c, [])
        import bisect
        i = bisect.bisect_left(lst, p - CO_BP)
        if i < len(lst) and lst[i] <= p + CO_BP:
            k += 1
    return k


ALLMQ = [(r['chromosome'], int(r['peak_bp'])) for r in MQ]


def shuffled(v):
    """|v| positions drawn without replacement from the observed meta-QTL positions: the trait labels move,
    the genomic landscape does not."""
    return random.sample(ALLMQ, len(v))


def uniform(v):
    """|v| positions placed uniformly at random, the null customary in the meta-QTL literature."""
    out = []
    for _ in v:
        c = random.choices(CHR, [LEN[x] for x in CHR])[0]
        out.append((c, random.randint(0, LEN[c])))
    return out


rows, pvals = [], []
for i, a in enumerate(cats):
    for b in cats[i + 1:]:
        obs = n_co(by_cat[a], by_cat[b])
        null = [n_co(shuffled(by_cat[a]), shuffled(by_cat[b])) for _ in range(N_PERM)]
        nullu = [n_co(uniform(by_cat[a]), uniform(by_cat[b])) for _ in range(N_PERM // 4)]
        mean = sum(null) / len(null)
        meanu = sum(nullu) / len(nullu)
        p_u = (1 + sum(x >= obs for x in nullu)) / (1 + len(nullu))
        p_hi = (1 + sum(x >= obs for x in null)) / (1 + len(null))
        p_lo = (1 + sum(x <= obs for x in null)) / (1 + len(null))
        p = min(p_hi, p_lo) * 2
        rows.append(dict(trait_a=a, trait_b=b, n_a=len(by_cat[a]), n_b=len(by_cat[b]), observed=obs,
                         expected=round(mean, 1), ratio=round(obs / mean, 2) if mean else None,
                         direction='more' if obs > mean else 'fewer', p=round(min(1, p), 4),
                         expected_uniform=round(meanu, 1), p_uniform=round(p_u, 4)))
        pvals.append(min(1, p))
order = sorted(range(len(pvals)), key=lambda i: pvals[i])
m = len(pvals)
q = [0] * m
prev = 1
for rank, i in enumerate(reversed(order), 1):
    prev = min(prev, pvals[i] * m / (m - rank + 1))
    q[i] = prev
for r, qq in zip(rows, q):
    r['q'] = round(qq, 4)
rows.sort(key=lambda r: r['q'])
with open(M / 'tables/trait_colocation.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
res['S2_colocation'] = {'pairs_tested': len(rows), 'co_window_kb': CO_BP // 1000,
                        'significant_q<0.05': [r for r in rows if r['q'] < 0.05]}

# ---------------------------------------------------------------- S3 protein-oil
PRO, OIL = 'Seed protein and amino acids', 'Seed oil and fatty acids'
pairs = []
if PRO in by_cat and OIL in by_cat:
    mem = defaultdict(list)
    for r in csv.DictReader(open(C / 'metaqtl_denovo_members.csv')):
        mem[r['mqtl_id']].append(r)
    mqp = [r for r in MQ if r['trait_category'] == PRO]
    mqo = [r for r in MQ if r['trait_category'] == OIL]
    for a in mqp:
        for b in mqo:
            if a['chromosome'] == b['chromosome'] and abs(int(a['peak_bp']) - int(b['peak_bp'])) <= CO_BP:
                pairs.append(dict(protein_mqtl=a['mqtl_id'], oil_mqtl=b['mqtl_id'], chromosome=a['chromosome'],
                                  protein_peak=int(a['peak_bp']), oil_peak=int(b['peak_bp']),
                                  distance_kb=round(abs(int(a['peak_bp']) - int(b['peak_bp'])) / 1000, 1),
                                  protein_studies=a['n_studies'], oil_studies=b['n_studies']))
    obs = len(pairs)
    null = []
    for _ in range(N_PERM):
        pick = random.sample(ALLMQ, len(mqp) + len(mqo))
        A, B = pick[:len(mqp)], pick[len(mqp):]
        bb = defaultdict(list)
        for c, p in B:
            bb[c].append(p)
        k = 0
        for c, p in A:
            k += sum(1 for x in bb.get(c, []) if abs(x - p) <= CO_BP)
        null.append(k)
    res['S3_protein_oil'] = {'protein_metaqtl': len(mqp), 'oil_metaqtl': len(mqo), 'co_located_pairs': obs,
                             'expected_random': round(sum(null) / len(null), 1),
                             'p_empirical': round((1 + sum(x >= obs for x in null)) / (1 + len(null)), 4),
                             'pairs': sorted(pairs, key=lambda r: r['distance_kb'])[:20]}

# ---------------------------------------------------------------- S4 meta-QTL on duplicated blocks
B = json.load(open(D / 'homoeolog_blocks.json'))


def project(c, p, pad=500_000):
    out = []
    for a, s1, e1, b, s2, e2, n, o, ks, ev in B:
        for (x, xs, xe, y, ys, ye) in ((a, s1, e1, b, s2, e2), (b, s2, e2, a, s1, e1)):
            if x == c and xs <= p <= xe:
                f = (p - xs) / max(1, xe - xs)
                t = ys + f * (ye - ys) if o >= 0 else ye - f * (ye - ys)
                out.append((y, t - pad, t + pad, ks, ev))
    return out


dup, dup_same = [], []
for i, a in enumerate(MQ):
    for y, lo, hi, ks, ev in project(a['chromosome'], int(a['peak_bp'])):
        for j, b in enumerate(MQ):
            if j <= i or b['chromosome'] != y or not (lo <= int(b['peak_bp']) <= hi):
                continue
            rec = dict(a=a['mqtl_id'], a_trait=a['trait_category'], a_loc=f"{a['chromosome']}:{int(a['peak_bp'])/1e6:.2f}",
                       b=b['mqtl_id'], b_trait=b['trait_category'], b_loc=f"{b['chromosome']}:{int(b['peak_bp'])/1e6:.2f}",
                       ks=ks, event={1: 'Glycine WGD', 2: 'legume WGD'}.get(ev, 'older/unassigned'),
                       same_trait=a['trait_category'] == b['trait_category'])
            dup.append(rec)
            if rec['same_trait'] and a['trait_category'] != 'Other':
                dup_same.append(rec)


def count_same(items):
    k = 0
    for i, (c, p, t) in enumerate(items):
        for y, lo, hi, ks, ev in project(c, p):
            for j, (c2, p2, t2) in enumerate(items):
                if j > i and c2 == y and lo <= p2 <= hi and t == t2 and t != 'Other':
                    k += 1
    return k


items = [(r['chromosome'], int(r['peak_bp']), r['trait_category']) for r in MQ]
null = []
labels = [t for _, _, t in items]
for _ in range(200):
    lab = labels[:]
    random.shuffle(lab)
    null.append(count_same([(c, p, t) for (c, p, _), t in zip(items, lab)]))
obs = len(dup_same)
res['S4_wgd_metaqtl'] = {
    'collinear_blocks': len(B), 'metaqtl_pairs_on_paralogous_blocks': len(dup),
    'pairs_for_the_same_trait': obs, 'expected_random_mean': round(sum(null) / len(null), 1),
    'p_empirical': round((1 + sum(x >= obs for x in null)) / (1 + len(null)), 4),
    'by_event': Counter(r['event'] for r in dup_same),
    'by_trait': Counter(r['a_trait'] for r in dup_same),
}
with open(M / 'tables/wgd_metaqtl.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(dup[0])); w.writeheader(); w.writerows(dup)
json.dump(res, open(M / 'synthesis.json', 'w'), indent=1, default=lambda o: dict(o))
print(json.dumps(res, indent=1, default=lambda o: dict(o))[:7000])
