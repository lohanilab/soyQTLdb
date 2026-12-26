"""Candidate discovery: meta-QTL x expression x pangenome.

For every de novo meta-QTL (scripts/soy/build_metaqtl_denovo.py) the genes of its confidence interval are
scored on three independent kinds of evidence:

  expression  - expressed (>= 2 TPM) in the tissues where the trait is formed, and preferentially so
                (>= 2x the mean of the other tissue groups); JGI Plant Gene Atlas, 199 samples, 29 tissues.
  function    - the annotation matches the trait's keyword set (src/lib/prioritize.ts).
  pangenome   - presence across the 60 Glycine max genomes of PGDD 2.0: core (60/60), soft-core (>= 54),
                shell (2-53) or private. A gene absent from part of the species is a candidate for a
                presence/absence variant behind the QTL; a core gene points to allelic rather than PAV variation.

Two results are reported:
  1. validation - cloned soybean genes (LegumeInfo curated gene functions) recovered inside meta-QTL intervals,
     and their rank among the genes of the interval, against a random-interval null.
  2. discovery  - intervals with no cloned gene whose top-ranked gene carries all three kinds of evidence.
Writes manuscript/discovery.json, manuscript/tables/metaqtl_candidates.csv and tables/discovery_shortlist.csv.
"""
import bisect, csv, gzip, json, random, re, sys
from collections import Counter, defaultdict
from pathlib import Path

csv.field_size_limit(10**9)
ROOT = Path(__file__).resolve().parents[2]
C, D, M = ROOT / 'data/curated', ROOT / 'public/data', ROOT / 'manuscript'
(M / 'tables').mkdir(parents=True, exist_ok=True)
random.seed(20261225)
LEN = json.load(open(C / 'chromosomes.json'))['lengths']

# ---------------------------------------------------------------- trait rules (same as the website)
ts = (ROOT / 'src/lib/prioritize.ts').read_text()
consts = {m.group(1): re.compile(m.group(2).replace('\\/', '/'), re.I) for m in re.finditer(r"const (\w+) = /(.+?)/i\s*$", ts, re.M)}
RULES = {}
for m in re.finditer(r"'([^']+)': \{ tissues: \[([^\]]*)\], keywords: (/.+?/i|\w+), why", ts):
    kw = m.group(3)
    RULES[m.group(1)] = ([t.strip(" '") for t in m.group(2).split(',') if t.strip()],
                         re.compile(kw[1:-2].replace('\\/', '/'), re.I) if kw.startswith('/') else consts[kw])
DEFAULT = (['leaf', 'shoot', 'seed'], None)

meta = json.loads((D / 'expression/meta.json').read_text())
groups, tg = meta['groups'], meta['tissue_group']
idx = {g: [i for i, k in enumerate(tg) if k == g] for g in groups}
reported = set(json.loads((D / 'expression/candidates.json').read_text())['genes'])

PAN = {}
pf = ROOT / 'data/raw/pangenome/glyma_pangroups.tsv'
if pf.exists():
    for r in csv.DictReader(open(pf), delimiter='\t'):
        if r['group']:
            PAN[r['gene']] = int(r['n_genomes'])
N_GEN, SOFT = 60, 54


def pan_class(g):
    n = PAN.get(g)
    if n is None:
        return ''
    return 'core' if n >= N_GEN else 'soft-core' if n >= SOFT else 'shell' if n >= 2 else 'private'


genes, annot = {}, {}
for c in LEN:
    rows = json.loads((D / f'expression/{c}.json').read_text())
    an = json.loads((D / f'expression/annot/{c}.json').read_text())
    lst = []
    for r in rows:
        tpm = r[7:]
        gm = {g: sum(tpm[i] for i in idx[g]) / len(idx[g]) for g in groups}
        a = an.get(r[0])
        lst.append(((r[1] + r[2]) / 2, r[0], gm, f'{a[0]} {a[1]} {a[2]} {a[3]}' if a else ''))
        annot[r[0]] = a[0] if a else ''
    lst.sort()
    genes[c] = lst
mids = {c: [g[0] for g in genes[c]] for c in genes}


def rank_interval(c, lo, hi, category):
    """Genes of the interval, best first. Score = expressed + preferential + function + reported."""
    tissues, kw = RULES.get(category, DEFAULT)
    out = []
    for mid, gid, gm, text in genes[c][bisect.bisect_left(mids[c], lo):bisect.bisect_left(mids[c], hi)]:
        inT = max(gm[t] for t in tissues)
        other = [gm[g] for g in groups if g not in tissues]
        e = inT >= 2
        p = e and bool(other) and inT >= 2 * max(other)
        f = bool(kw and text and kw.search(text))
        k = gid in reported
        out.append(dict(gene=gid, score=e + p + f + k, expr=e, pref=p, func=f, reported=k,
                        tpm=round(inT, 1), pan=pan_class(gid), n_gen=PAN.get(gid), protein=annot.get(gid, '')[:90]))
    out.sort(key=lambda r: (-r['score'], -(r['func'] + r['reported']), -r['tpm']))
    return out


MQ = list(csv.DictReader(open(C / 'metaqtl_denovo.csv')))
CG = {r['gene']: r for r in csv.DictReader(open(D / 'cloned_genes.csv')) if r['gene']}
res = {'n_metaqtl': len(MQ), 'pangenome_loaded': bool(PAN)}

rows, short = [], []
hit_rank, n_with_cloned, n_intervals = [], 0, 0
for q in MQ:
    c, lo, hi = q['chromosome'], int(q['start_bp']), int(q['end_bp'])
    rk = rank_interval(c, lo, hi, q['trait_category'])
    if not rk:
        continue
    n_intervals += 1
    cl = [g for g in rk if g['gene'] in CG]
    if cl:
        n_with_cloned += 1
        hit_rank.append(min(rk.index(g) + 1 for g in cl))
    for i, g in enumerate(rk[:5], 1):
        rows.append(dict(mqtl_id=q['mqtl_id'], trait_category=q['trait_category'], chromosome=c, start=lo, end=hi,
                         n_studies=q['n_studies'], n_genes=len(rk), rank=i, **g,
                         cloned_gene=CG.get(g['gene'], {}).get('symbol', '')))
    top = rk[0]
    if not cl and top['score'] >= 3 and top['expr'] and top['func'] and (top['pan'] or not PAN):
        short.append(dict(mqtl_id=q['mqtl_id'], trait_category=q['trait_category'],
                          locus=f"{c}:{lo/1e6:.2f}-{hi/1e6:.2f} Mb", ci_kb=q['ci_kb'], n_studies=q['n_studies'],
                          n_genes=len(rk), gene=top['gene'], score=top['score'],
                          evidence=''.join(k for k, v in (('E', top['expr']), ('P', top['pref']), ('F', top['func']), ('C', top['reported'])) if v),
                          tpm=top['tpm'], pangenome=top['pan'], n_genomes=top['n_gen'], protein=top['protein'],
                          example_loci=q['example_loci']))

# Null intervals are matched on gene density: meta-QTL and cloned genes both sit in the gene-rich half of
# the genome, so a uniform-random interval would make the overlap look enriched whatever the biology.
from collections import defaultdict as _dd
GDENS = _dd(lambda: _dd(int))
for _l in gzip.open(ROOT / 'data/raw/annotation/glyma.Wm82.gnm4.ann1.T8TQ.gene_models_main.bed.gz', 'rt'):
    _f = _l.split('\t'); _c = _f[0].split('.')[-1]
    if _c in LEN:
        GDENS[_c][int(_f[1]) // 1_000_000] += 1
ALLW = [(c, w) for c in LEN for w in range(int(LEN[c] / 1e6) + 1)]
_cnt = sorted(GDENS[c][w] for c, w in ALLW)
DEC = [_cnt[int(len(_cnt) * i / 10)] for i in range(1, 10)]
dec = lambda n: sum(1 for d in DEC if n > d)
POOL = _dd(list)
for c, w in ALLW:
    POOL[dec(GDENS[c][w])].append((c, w))


def cloned_hits_uniform(ivs):
    k = 0
    for c, w, cat, d in ivs:
        cc = random.choices(list(LEN), [LEN[x] for x in LEN])[0]
        s = random.randint(0, max(0, LEN[cc] - w))
        if any(g['gene'] in CG for g in rank_interval(cc, s, s + w, cat)):
            k += 1
    return k


def cloned_hits(ivs):
    k = 0
    for c, w, cat, d in ivs:
        cc, ww = random.choice(POOL[d] or ALLW)
        s = min(max(0, ww * 1_000_000 + random.randint(-400_000, 400_000)), max(0, LEN[cc] - w))
        if any(g['gene'] in CG for g in rank_interval(cc, s, s + w, cat)):
            k += 1
    return k


ivs = []
for q in MQ:
    c, lo, hi = q['chromosome'], int(q['start_bp']), int(q['end_bp'])
    g = sum(GDENS[c][w] for w in range(lo // 1_000_000, hi // 1_000_000 + 1)) / max(1, (hi - lo) / 1e6)
    ivs.append((c, hi - lo, q['trait_category'], dec(g)))
null = [cloned_hits(ivs) for _ in range(200)]
null_u = [cloned_hits_uniform(ivs) for _ in range(200)]
res['validation'] = {
    'intervals_with_genes': n_intervals, 'cloned_genes_total': len(CG),
    'metaqtl_containing_a_cloned_gene': n_with_cloned,
    'random_expectation_mean': round(sum(null) / len(null), 1),
    'p_empirical': round((1 + sum(x >= n_with_cloned for x in null)) / (1 + len(null)), 4),
    'expected_uniform_null_mean': round(sum(null_u) / len(null_u), 1),
    'p_uniform_null': round((1 + sum(x >= n_with_cloned for x in null_u)) / (1 + len(null_u)), 4),
    'cloned_gene_ranked_first': sum(1 for r in hit_rank if r == 1),
    'cloned_gene_in_top3': sum(1 for r in hit_rank if r <= 3),
    'median_rank_of_cloned_gene': sorted(hit_rank)[len(hit_rank) // 2] if hit_rank else None,
}
res['pangenome_classes'] = {
    'all_ranked_genes': Counter(r['pan'] for r in rows if r['pan']),
    'rank1_genes': Counter(r['pan'] for r in rows if r['rank'] == 1 and r['pan']),
    'cloned_genes': Counter(pan_class(g) for g in CG if pan_class(g)),
}
res['discovery'] = {'shortlist': len(short), 'by_category': Counter(r['trait_category'] for r in short),
                    'pangenome': Counter(r['pangenome'] for r in short)}
with open(M / 'tables/metaqtl_candidates.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
short.sort(key=lambda r: (-int(r['n_studies']), r['mqtl_id']))
if short:
    with open(M / 'tables/discovery_shortlist.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(short[0])); w.writeheader(); w.writerows(short)
json.dump(res, open(M / 'discovery.json', 'w'), indent=1, default=lambda o: dict(o))
print(json.dumps(res, indent=1, default=lambda o: dict(o)))
print('\nTop of the shortlist:')
for r in short[:15]:
    print(f"  {r['mqtl_id']} {r['locus']:<22} {r['trait_category']:<32} {r['n_studies']:>3} studies  {r['gene']}  {r['pangenome']:<9} {r['protein'][:60]}")
