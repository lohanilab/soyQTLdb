"""SSBP meta-GWAS loci (Wm82_NJAU gnm1) -> Wm82.a4 by gene-anchor interpolation.

Anchors: genes whose numbers match between the NJAU annotation (GmW82.04G059700) and Wm82.a4 (Glyma.04G059700),
on the same chromosome, kept only where they form a collinear (monotone) chain. A position is moved by linear
interpolation between the two flanking anchors; positions outside the chain or between anchors > 2 Mb apart
are left unplaced. Writes data/curated/ssbp_loci.csv; prints the anchor check.
"""
import bisect, csv, gzip, json, os, re
from collections import defaultdict
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
RAW = os.path.join(ROOT, 'data', 'raw', 'ssbp')

a4 = {}
for c in range(1, 21):
    for g in json.load(open(os.path.join(ROOT, f'public/data/expression/Gm{c:02d}.json'))):
        a4[g[0][6:]] = (f'Gm{c:02d}', (g[1] + g[2]) // 2)          # '04G059700' -> (chr, mid)
pairs = defaultdict(list)
for line in gzip.open(os.path.join(RAW, 'Wm82_NJAU.gnm1.ann1.KM71.bed.gz'), 'rt'):
    f = line.split('\t')
    m = re.search(r'GmW82\.(\d\dG\d{6})', f[6] if len(f) > 6 else f[3])
    c = re.search(r'Gm(\d\d)$', f[0])
    if m and c and m.group(1) in a4 and a4[m.group(1)][0] == f'Gm{c.group(1)}':
        pairs[f'Gm{c.group(1)}'].append(((int(f[1]) + int(f[2])) // 2, a4[m.group(1)][1]))


def lis(pts):
    pts.sort()
    tails, idx, prev = [], [], [-1] * len(pts)
    for i, (_, y) in enumerate(pts):
        k = bisect.bisect_left([pts[j][1] for j in idx], y) if idx else 0
        if k == len(idx):
            idx.append(i)
        else:
            idx[k] = i
        prev[i] = idx[k - 1] if k else -1
    out, i = [], idx[-1] if idx else -1
    while i >= 0:
        out.append(pts[i]); i = prev[i]
    return out[::-1]


CHAIN = {}
for c, pts in pairs.items():
    ch = lis(pts)
    CHAIN[c] = ([x for x, _ in ch], [y for _, y in ch])
    print(f'{c}: {len(pts):,} shared genes, {len(ch):,} in collinear chain')


def lift(c, p):
    if c not in CHAIN:
        return None
    xs, ys = CHAIN[c]
    i = bisect.bisect_right(xs, p) - 1
    if i < 0 or i >= len(xs) - 1 or xs[i + 1] - xs[i] > 2_000_000:
        return None
    return int(ys[i] + (p - xs[i]) * (ys[i + 1] - ys[i]) / (xs[i + 1] - xs[i]))


info = json.load(open(os.path.join(RAW, 'traits.json')))
out, miss = [], 0
for r in csv.DictReader(open(os.path.join(RAW, 'qtl.tsv')), delimiter='\t'):
    m = re.match(r'(\d+):(\d+)-(\d+)', r['region'])
    s = re.match(r'rs:(\d+):(\d+)', r['lead_snp'])
    if not m or not s:
        continue
    c = f'Gm{int(m.group(1)):02d}'
    a, b, pk = lift(c, int(m.group(2))), lift(c, int(m.group(3))), lift(c, int(s.group(2)))
    ti = info.get(r['trait'], {})
    if a is None or b is None:
        miss += 1
    out.append(dict(trait_code=r['trait'], trait_full=ti.get('traitFullName') or r['trait'], category=ti.get('traitCategory', ''),
                    strategy=r['strategy'], lead_snp=r['lead_snp'], alleles=r['alleles'], p=r['p'], freq=r['freq'], beta=r['beta'],
                    se=r['se'], z=r['z'], pleiotropy=r['pleiotropy'], chromosome=c,
                    njau_start=m.group(2), njau_end=m.group(3), njau_peak=s.group(2),
                    start_bp=min(a, b) if a is not None and b is not None else '', end_bp=max(a, b) if a is not None and b is not None else '',
                    peak_bp=pk if pk is not None else '', studies=ti.get('studyCount', ''), accessions=ti.get('accessionCount', '')))
with open(os.path.join(ROOT, 'data', 'curated', 'ssbp_loci.csv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
print(f'{len(out):,} SSBP loci, {len(out) - miss:,} placed on Wm82.a4')
# check against the gene table example: GmW82.04G059700 at NJAU Gm04:4,693,270-4,693,648 -> a4 Glyma.04G059700 4,883,626-4,887,283
print('check', lift('Gm04', 4693459), 'expected ~', a4['04G059700'][1])
