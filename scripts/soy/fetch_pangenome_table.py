"""Gene -> pan-gene group table for Wm82.a4 from the PGDD 2.0 pangenome API (Glycine_max, 60 genomes).
The API returns at most 25 groups per query, so genes are covered by ID prefix (Glyma.18G022 = 1,000 gene numbers);
a prefix that overflows is split into ten longer ones. Output: data/raw/pangenome/glyma_pangroups.tsv
(gene, group, n_genomes, n_glyma_in_group). Cached per prefix; resumable."""
import gzip, json, re, sys, time, urllib.request, urllib.parse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'data/raw/pangenome'; CACHE = OUT / 'cache'; CACHE.mkdir(parents=True, exist_ok=True)
API = 'https://chibba.agtec.uga.edu/api/pangenome/genus/Glycine_max/gene?q='
genes = set()
for l in gzip.open(ROOT / 'data/raw/annotation/glyma.Wm82.gnm4.ann1.T8TQ.gene_models_main.bed.gz', 'rt'):
    g = re.sub(r'^.*\.ann\d+\.', '', l.split('\t')[3]).rsplit('.', 1)[0]
    if re.match(r'Glyma\.\d\dG\d{6}$', g): genes.add(g)
prefixes = sorted({g[:12] for g in genes})
print(len(genes), 'genes', len(prefixes), 'prefixes', flush=True)

def get(p):
    f = CACHE / (p + '.json')
    if f.exists(): return json.loads(f.read_text())
    for t in range(5):
        try:
            d = json.load(urllib.request.urlopen(urllib.request.Request(API + urllib.parse.quote(p), headers={'User-Agent': 'SoybeanQTLdb-pangenome/1.0'}), timeout=120))
            f.write_text(json.dumps(d)); return d
        except Exception as e:
            time.sleep(5 * (t + 1))
    return None

def walk(p):
    d = get(p)
    if d is None: return [p + ':FAILED']
    out = [d]
    if d.get('more') and len(p) < 15:
        for k in '0123456789':
            sub = p + k
            if any(g.startswith(sub) for g in genes): out += walk(sub)
    return out

done = 0; res = []
with ThreadPoolExecutor(8) as ex:
    for r in ex.map(walk, prefixes):
        res += r; done += 1
        if done % 200 == 0: print(done, '/', len(prefixes), flush=True)
groups = {}
for d in res:
    if isinstance(d, str): print(d); continue
    for row in d.get('rows', []):
        groups[row['id']] = row
assign = {}
for gid, row in groups.items():
    gl = [x.split('_', 1)[1].rsplit('.', 1)[0] for cell in row['genes'] for x in cell.split(',') if x.startswith('Glyma_')]
    for g in gl: assign[g] = (gid, row['n'], len(gl))
with open(OUT / 'glyma_pangroups.tsv', 'w') as fh:
    fh.write('gene\tgroup\tn_genomes\tn_glyma_in_group\n')
    for g in sorted(genes):
        gid, n, k = assign.get(g, ('', 0, 0)); fh.write(f'{g}\t{gid}\t{n}\t{k}\n')
print('groups', len(groups), 'genes assigned', sum(1 for g in genes if g in assign), 'of', len(genes))
