"""Gene expression across soybean organs for the website (public/data/expression/), in the WheatQTLdb format.

Source (used as published, not re-quantified)
  Sreedasyam A et al. (2023) Wm82.a4 expression atlas, as distributed by the LIS datastore:
  Glycine/max/expression/Wm82.gnm4.ann1.expr.Wm82.Sreedasyam_Plott_2023 (values.tsv.gz = TPM per gene, 199 samples;
  samples.tsv.gz = tissue and replicate group). Gene coordinates: Wm82.gnm4.ann1 gene_models_main.bed.

Samples are collapsed into 29 tissues in six organ groups; the diurnal (leaf, nodule, shoot tip) and nitrogen series
are averaged within their tissue, seed development stages are kept apart.

Per gene: mean TPM per tissue, max, tau (Yanai 2005, log2(TPM+1)), peak group, seed-preferential call (highest in
seed and >= 2x every other group). Checks stop the script if TPM columns do not sum to ~1e6, a sample has no tissue,
or < 85% of genes in the bed (the atlas covers 89%) have expression values.

Outputs: meta.json, Gm01..Gm20.json  ([gene, start, end, strand, tau x100, peak group (-1 none), seed-pref 0/1, tpm x 29]),
annot/Gm01..Gm20.json ({gene: [description, arabidopsis symbol, pfam/panther, GO ids, 0, ""]}).
"""
import gzip, json, math, os, re, sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / 'data/raw'
E = 'Wm82.gnm4.ann1.expr.Wm82.Sreedasyam_Plott_2023'
VAL = RAW / f'expression/glyma.{E}.values.tsv.gz'
SAM = RAW / f'expression/glyma.{E}.samples.tsv.gz'
BED = RAW / 'annotation/glyma.Wm82.gnm4.ann1.T8TQ.gene_models_main.bed.gz'
GANN = RAW / 'annotation/glyma.Wm82.gnm4.ann1.T8TQ.info_gene_annot.txt.gz'
ANN = RAW / 'annotation/glyma.Wm82.gnm4.ann1.T8TQ.info_annot.txt.gz'
OUT = ROOT / 'public/data/expression'

GROUPS = ['root', 'nodule', 'shoot', 'leaf', 'flower', 'seed']
TISSUES = [  # (label, group, replicate groups averaged)
    ('root', 'root', ['root.standard']),
    ('root, nitrogen treatments', 'root', ['root.ammonium', 'root.nitrate', 'root.urea']),
    ('root, symbiotic', 'root', ['root.symbiotic_condition']),
    ('lateral root', 'root', ['lateral_root.standard']),
    ('root tip', 'root', ['root_tip.standard']),
    ('nodule (diurnal mean)', 'nodule', [f'nodules.{t}' for t in ('130AM', '330AM', '530AM', '730AM', '930AM', '1130AM', '130PM', '330PM', '530PM', '730PM', '930PM', '1130PM')]),
    ('nodule, symbiotic', 'nodule', ['nodules.symbiotic_condition']),
    ('shoot tip', 'shoot', ['shoot_tip.standard']),
    ('shoot tip (diurnal mean)', 'shoot', [f'shoot_tip.{t}' for t in ('130AM', '330AM', '530AM', '730AM', '930AM', '1130AM', '130PM', '330PM', '530PM', '730PM', '930PM', '1130PM')]),
    ('stem', 'shoot', ['stem.standard']),
    ('leaf', 'leaf', ['leaf.standard']),
    ('leaf (diurnal mean)', 'leaf', [f'leaf.{t}' for t in ('130AM', '330AM', '530AM', '730AM', '930AM', '1130AM', '130PM', '330PM', '530PM', '730PM', '930PM', '1130PM')]),
    ('leaf, nitrogen treatments', 'leaf', ['leaf.ammonium', 'leaf.nitrate', 'leaf.urea']),
    ('leaf, symbiotic', 'leaf', ['leaf.symbiotic_condition']),
    *[(f'trifoliate leaf, stage {i}', 'leaf', [f'leaf.trifoliate_stage_{i}']) for i in range(1, 6)],
    ('flower, unopened', 'flower', ['flower.unopen']),
    ('flower, open', 'flower', ['flower.open']),
    *[(f'seed S{i}', 'seed', [f'seed.seed_s{i}']) for i in (1, 3, 4, 5, 6, 7, 8, 9)],
]


def fail(m):
    sys.exit(f'CHECK FAILED: {m}')


def rnd(x):
    return 0 if x < 0.05 else (round(x, 1) if x < 10 else (round(x) if x < 1e4 else int(round(x, -1))))


# samples -> replicate group
grp_of = {}
for line in gzip.open(SAM, 'rt'):
    if line.startswith('#'):
        continue
    f = line.rstrip('\n').split('\t')
    grp_of[f[0]] = f[8]
tissue_cols = []
f = gzip.open(VAL, 'rt')
head = f.readline().rstrip('\n').split('\t')[1:]
for s in head:
    if s not in grp_of:
        fail(f'sample {s} has no metadata')
# per tissue: list of replicate groups -> list of column indices; tissue mean = mean of replicate-group means
rg_cols = defaultdict(list)
for i, s in enumerate(head):
    rg_cols[grp_of[s]].append(i)
for lab, g, rgs in TISSUES:
    missing = [r for r in rgs if r not in rg_cols]
    if missing:
        fail(f'{lab}: replicate groups not in data: {missing}')
used = {r for _, _, rgs in TISSUES for r in rgs}
unused = sorted(set(rg_cols) - used)
if unused:
    fail(f'replicate groups not assigned to a tissue: {unused}')

expr = {}
colsum = [0.0] * len(head)
for line in f:
    v = line.rstrip('\n').split('\t')
    gid = re.sub(r'^glyma\.Wm82\.gnm4\.ann1\.', '', v[0])
    x = [float(t or 0) for t in v[1:]]
    for i, t in enumerate(x):
        colsum[i] += t
    tp = []
    for lab, g, rgs in TISSUES:
        means = [sum(x[i] for i in rg_cols[r]) / len(rg_cols[r]) for r in rgs]
        tp.append(sum(means) / len(means))
    expr[gid] = tp
if min(colsum) < 0.98e6 or max(colsum) > 1.02e6:
    fail('TPM columns do not sum to 1e6')

span = {}  # one entry per gene (the bed has one line per transcript)
for line in gzip.open(BED, 'rt'):
    c, s, e, _, _, strand, gid = line.rstrip('\n').split('\t')[:7]
    m = re.search(r'\.Gm(\d+)$', c)
    if not m:
        continue
    gid = re.sub(r'^glyma\.Wm82\.gnm4\.ann1\.', '', gid)
    k = (f'Gm{m.group(1)}', gid)
    o = span.get(k)
    span[k] = (int(s) + 1, int(e), strand) if not o else (min(o[0], int(s) + 1), max(o[1], int(e)), strand)
genes = defaultdict(list)
for (c, gid), (s, e, strand) in span.items():
    genes[c].append((gid, s, e, strand))
n_bed = sum(len(v) for v in genes.values())
n_with = sum(1 for v in genes.values() for g in v if g[0] in expr)
if n_with / n_bed < 0.85:  # the published atlas quantified 47,095 of 52,673 a4 genes
    fail(f'only {n_with}/{n_bed} genes have expression')

gidx = {g: GROUPS.index(g) for g in GROUPS}
tgroup = [g for _, g, _ in TISSUES]
OUT.mkdir(parents=True, exist_ok=True)
n_expr = n_pref = 0
for c, lst in sorted(genes.items()):
    rows = []
    for gid, s, e, strand in sorted(lst, key=lambda t: t[1]):
        tp = expr.get(gid)
        if tp is None:
            continue
        mx = max(tp)
        lg = [math.log2(t + 1) for t in tp]
        tau = 0 if max(lg) == 0 else sum(1 - t / max(lg) for t in lg) / (len(lg) - 1)
        gm = [max(tp[i] for i in range(len(tp)) if tgroup[i] == g) for g in GROUPS]
        peak = gm.index(max(gm)) if mx >= 1 else -1
        pref = int(peak == GROUPS.index('seed') and all(gm[peak] >= 2 * gm[j] for j in range(len(GROUPS)) if j != peak))
        n_expr += mx >= 1
        n_pref += pref
        rows.append([gid, s, e, strand, int(round(tau * 100)), peak, pref, *[rnd(t) for t in tp]])
    json.dump(rows, open(OUT / f'{c}.json', 'w'), separators=(',', ':'))

# annotation per chromosome
desc = {}
for line in gzip.open(GANN, 'rt'):
    p = line.rstrip('\n').split('\t')
    if len(p) >= 2:
        desc[p[0]] = re.sub(r'^(?:(?:Dbxref|Ontology_term|Note)=[^;]*;)+', '', p[1]).strip()
extra = {}
for line in gzip.open(ANN, 'rt'):
    if line.startswith('#'):
        continue
    p = line.rstrip('\n').split('\t') + [''] * 13
    if p[1] not in extra:
        extra[p[1]] = (p[11], ';'.join(x for x in (p[4], p[5]) if x), p[9])
(OUT / 'annot').mkdir(exist_ok=True)
for c, lst in genes.items():
    d = {}
    for gid, *_ in lst:
        sym, dom, go = extra.get(gid, ('', '', ''))
        d[gid] = [desc.get(gid, ''), sym, dom, go, 0, '']
    json.dump(d, open(OUT / 'annot' / f'{c}.json', 'w'), separators=(',', ':'))

reps = {lab: sum(len(rg_cols[r]) for r in rgs) for lab, _, rgs in TISSUES}
meta = {
    'tissues': [t for t, _, _ in TISSUES], 'tissue_group': tgroup, 'groups': GROUPS,
    'samples_per_tissue': [reps[t] for t, _, _ in TISSUES], 'n_samples': len(head), 'n_genes': n_with,
    'n_expressed': n_expr, 'n_grain_preferential': n_pref, 'pref_group': 'seed',
    'assembly': 'Williams 82 a4 (Wm82.gnm4), Wm82.a4.v1 gene models (LIS datastore Wm82.gnm4.ann1.T8TQ)',
    'source': 'Sreedasyam A et al. (2023) JGI Plant Gene Atlas: an updateable transcriptome resource to improve functional gene descriptions across the plant kingdom. Nucleic Acids Research 51:8383-8401 (Wm82.a4 data via the LIS datastore)',
    'doi': 'https://doi.org/10.1093/nar/gkad616',
    'project': 'SRA (see samples.tsv)', 'browser': 'https://www.soybase.org/tools/expression/',
    'checks': {'genes_with_expression': round(n_with / n_bed, 4), 'tpm_column_sum_range': [round(min(colsum)), round(max(colsum))]},
}
json.dump(meta, open(OUT / 'meta.json', 'w'), indent=1)
print(f'{n_with:,}/{n_bed:,} genes with expression, {n_expr:,} expressed, {n_pref:,} seed-preferential; {len(TISSUES)} tissues')
