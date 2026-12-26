"""Genome-wide physical meta-QTL across every source in SoybeanQTLdb (Wm82.a4).

Published soybean meta-analyses each cover one trait group on a genetic map. Here every placed QTL and GWAS
association in the database is used, on the physical map, one analysis per trait category:

1. One observation per independent study per locus. A study's records closer than MERGE_BP are merged into
   their weighted mean, so repeated trials or environments of one paper do not count twice.
2. An observation is a peak x with a variance: (interval/2 / 1.96)^2 for an interval, else PEAK_SD_BP^2 for a
   point (a GWAS SNP). Intervals wider than MAX_IV are dropped.
3. Per chromosome, observations are clustered (gap > CLUST_GAP starts a new cluster), then the Goffinet &
   Gerber (2000) mixture of k components with known variances is fitted by EM for k = 1..min(K_MAX, n-1) and
   k chosen by BIC. A component is kept as a meta-QTL when at least MIN_STUDIES independent studies support it.
4. The 95% confidence interval of a component is mu +- 1.96 * sqrt(1 / sum(1/var_i)) over its members
   (Goffinet & Gerber 2000, eq. 7), widened to MIN_CI_BP at the least.

Outputs data/curated/metaqtl_denovo.csv, metaqtl_denovo_members.csv and public/data/metaqtl_denovo.csv.
"""
import csv, json, math, re, sys
from collections import defaultdict
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from traits import category

csv.field_size_limit(10**9)
ROOT = Path(__file__).resolve().parents[2]
C, D = ROOT / 'data/curated', ROOT / 'public/data'
MERGE_BP = 2_000_000      # records of one study closer than this are one observation
PEAK_SD_BP = 500_000      # sd given to a point observation (a GWAS lead SNP)
MAX_IV = 20_000_000       # drop intervals wider than this
CLUST_GAP = 10_000_000    # gap that starts a new cluster
K_MAX = 12
MIN_STUDIES = 3
MIN_CI_BP = 100_000
LEN = json.load(open(C / 'chromosomes.json'))['lengths']


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def study_of(r):
    d = re.sub(r'^https?://(dx\.)?doi\.org/', '', (r['doi'] or '').strip().lower())
    return d or (r['reference'] or '').strip().lower()[:80] or (r['collection'] or r['source'])


# ---------------------------------------------------------------- observations
obs = defaultdict(list)   # (category, chromosome) -> [x, var, study, record_ids, source]
raw = defaultdict(list)
for r in csv.DictReader(open(C / 'loci.csv')):
    if r['record_type'] == 'meta-QTL' or r['chromosome'] not in LEN:
        continue
    s, e = num(r['start_bp']), num(r['end_bp'])
    if s is None:
        continue
    e = e if e is not None else s
    if e < s:
        s, e = e, s
    if e - s > MAX_IV:
        continue
    st = study_of(r)
    if not st:
        continue
    cat = category(r['trait'], r.get('trait_original', '')) or 'Other'
    raw[(cat, r['chromosome'], st)].append((s, e, r['source'], r.get('locus_name', '')))

for (cat, chrom, st), rows in raw.items():
    rows.sort()
    cur = []
    def flush(cur):
        if not cur:
            return
        xs = [(a + b) / 2 for a, b, _, _ in cur]
        hw = [max((b - a) / 2, 0) for a, b, _, _ in cur]
        x = sum(xs) / len(xs)
        h = min(hw) if any(hw) else 0           # narrowest interval of the study at this locus
        var = (h / 1.96) ** 2 if h > 0 else PEAK_SD_BP ** 2
        obs[(cat, chrom)].append([x, var, st, len(cur), cur[0][2], cur[0][3]])
    for row in rows:
        if cur and row[0] - cur[-1][1] > MERGE_BP:
            flush(cur); cur = []
        cur.append(row)
    flush(cur)


# ---------------------------------------------------------------- Goffinet & Gerber EM
def em(x, v, k, iters=400):
    n = len(x)
    lo, hi = min(x), max(x)
    mu = [lo + (hi - lo) * (i + 0.5) / k for i in range(k)]
    pi = [1 / k] * k
    ll_old = None
    for _ in range(iters):
        w = []
        for xi, vi in zip(x, v):
            d = [pi[j] * math.exp(-((xi - mu[j]) ** 2) / (2 * vi)) / math.sqrt(2 * math.pi * vi) for j in range(k)]
            t = sum(d) or 1e-300
            w.append([di / t for di in d])
        for j in range(k):
            num_ = sum(w[i][j] * x[i] / v[i] for i in range(n))
            den = sum(w[i][j] / v[i] for i in range(n))
            if den > 0:
                mu[j] = num_ / den
            pi[j] = max(sum(w[i][j] for i in range(n)) / n, 1e-6)
        ll = sum(math.log(sum(pi[j] * math.exp(-((x[i] - mu[j]) ** 2) / (2 * v[i])) / math.sqrt(2 * math.pi * v[i])
                              for j in range(k)) or 1e-300) for i in range(n))
        if ll_old is not None and abs(ll - ll_old) < 1e-6:
            break
        ll_old = ll
    return mu, pi, ll_old, w


rows_out, members_out = [], []
mid = 0
for (cat, chrom), O in sorted(obs.items()):
    O.sort()
    clusters, cur = [], []
    for o in O:
        if cur and o[0] - cur[-1][0] > CLUST_GAP:
            clusters.append(cur); cur = []
        cur.append(o)
    if cur:
        clusters.append(cur)
    for cl in clusters:
        n = len(cl)
        if len({o[2] for o in cl}) < MIN_STUDIES:
            continue
        x = [o[0] for o in cl]; v = [o[1] for o in cl]
        best = None
        for k in range(1, min(K_MAX, n - 1) + 1):
            mu, pi, ll, w = em(x, v, k)
            bic = -2 * ll + (2 * k - 1) * math.log(n)
            if best is None or bic < best[0]:
                best = (bic, k, mu, pi, w)
        _, k, mu, pi, w = best
        for j in range(k):
            mem = [i for i in range(n) if max(range(k), key=lambda t: w[i][t]) == j]
            studies = {cl[i][2] for i in mem}
            if len(studies) < MIN_STUDIES:
                continue
            ci = 1.96 / math.sqrt(sum(1 / cl[i][1] for i in mem))
            ci = max(ci, MIN_CI_BP / 2)
            s, e = max(0, mu[j] - ci), min(LEN[chrom], mu[j] + ci)
            mid += 1
            name = f'MQ{mid:04d}'
            rows_out.append(dict(mqtl_id=name, trait_category=cat, chromosome=chrom, peak_bp=round(mu[j]),
                                 start_bp=round(s), end_bp=round(e), ci_kb=round((e - s) / 1000, 1),
                                 n_studies=len(studies), n_observations=len(mem),
                                 n_records=sum(cl[i][3] for i in mem),
                                 sources='; '.join(sorted({cl[i][4] for i in mem})),
                                 k_in_cluster=k, example_loci='; '.join(sorted({cl[i][5] for i in mem if cl[i][5]})[:4])))
            for i in mem:
                members_out.append(dict(mqtl_id=name, trait_category=cat, chromosome=chrom, obs_bp=round(cl[i][0]),
                                        sd_kb=round(math.sqrt(cl[i][1]) / 1000, 1), study=cl[i][2],
                                        source=cl[i][4], n_records=cl[i][3], locus=cl[i][5]))

rows_out.sort(key=lambda r: (r['chromosome'], r['peak_bp']))
with open(C / 'metaqtl_denovo.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows_out[0])); w.writeheader(); w.writerows(rows_out)
with open(C / 'metaqtl_denovo_members.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(members_out[0])); w.writeheader(); w.writerows(members_out)
print(f'{len(rows_out):,} meta-QTL from {len(members_out):,} observations')
ci = sorted(r['ci_kb'] for r in rows_out)
print('CI kb: median', ci[len(ci) // 2], 'mean', round(sum(ci) / len(ci), 1), 'min', ci[0], 'max', ci[-1])
from collections import Counter
print(Counter(r['trait_category'] for r in rows_out).most_common())
