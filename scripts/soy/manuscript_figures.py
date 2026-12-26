"""Data figures of the SoybeanQTLdb manuscript (Figures 2-4). Figure 1 is the site screenshot montage.

Fig 2  Content. a: records per 1-Mb window along the 20 chromosomes, with hotspots and cloned genes;
       b: records and studies by source; c: records by trait category.
Fig 3  The genomic landscape and the choice of null. a: gene density and record density along Gm06;
       b: share of each class of locus falling in gene-poor windows; c: QTL interval width, gene-rich vs
       gene-poor; d: three enrichment tests under the uniform and the gene-density-matched null;
       e: trait-pair co-location, observed/expected under each null.
Fig 4  Meta-analysis. a: confidence-interval width of the 852 meta-QTL against the input intervals;
       b: meta-QTL per trait category; c: a worked locus.
Writes manuscript/figures/Figure{2,3,4}.tif and .png (600 dpi, LZW).
"""
import csv, gzip, json, re
from collections import Counter, defaultdict
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from PIL import Image

csv.field_size_limit(10**9)
ROOT = Path(__file__).resolve().parents[2]
D, C, M = ROOT / 'public/data', ROOT / 'data/curated', ROOT / 'manuscript'
(M / 'figures').mkdir(parents=True, exist_ok=True)
plt.rcParams.update({'font.family': 'Arial', 'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6})
LEN = json.load(open(C / 'chromosomes.json'))['lengths']
CHR = sorted(LEN)
A = json.load(open(M / 'analyses.json'))
S = json.load(open(M / 'synthesis.json'))
V = json.load(open(M / 'discovery.json'))['validation']
GREEN, BLUE, RED, GREY, VIOLET = '#2f6f4f', '#3f7fb5', '#c0392b', '#bdc3c7', '#9b5fb5'
SRC = {'SoyBase': 'SoyBase', 'SoyOmics': 'SoyOmics', 'SSBP': 'SSBP', 'Literature (auto)': 'Literature',
       'Literature': 'Literature', 'Published meta-QTL': 'Meta-QTL', 'Meta-QTL paper input': 'Literature'}
SRC_COL = {'SoyBase': GREEN, 'SoyOmics': '#7fb069', 'SSBP': BLUE, 'Literature': '#e0a235', 'Meta-QTL': VIOLET}


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def save(fig, name):
    png = M / 'figures' / f'{name}.png'
    fig.savefig(png, dpi=600, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    im = Image.open(png).convert('RGB')
    im.save(M / 'figures' / f'{name}.tif', dpi=(600, 600), compression='tiff_lzw')
    print(f'{name}: {im.width}x{im.height} px, {im.width/600*25.4:.0f} mm wide at 600 dpi')


L = list(csv.DictReader(open(C / 'loci.csv')))
P = [r for r in L if r['chromosome'] in LEN and num(r['start_bp']) is not None]
H = list(csv.DictReader(open(D / 'hotspots.csv')))
for h in H:
    h['s'], h['e'] = int(h['start']), int(h['end'])
CG = [r for r in csv.DictReader(open(D / 'cloned_genes.csv')) if r['chromosome'] and r['position']]
MQ = list(csv.DictReader(open(C / 'metaqtl_denovo.csv')))
dens = defaultdict(Counter)
for l in gzip.open(ROOT / 'data/raw/annotation/glyma.Wm82.gnm4.ann1.T8TQ.gene_models_main.bed.gz', 'rt'):
    f = l.split('\t')
    c = f[0].split('.')[-1]
    if c in LEN:
        dens[c][int(f[1]) // 1_000_000] += 1
cut = S['S1_setup']['median_genes_per_Mb']

# =================================================================== Figure 2
fig = plt.figure(figsize=(7.2, 7.6))
gs = fig.add_gridspec(2, 2, height_ratios=[1.6, 1], width_ratios=[1, 1.2], hspace=0.33, wspace=0.5)
ax = fig.add_subplot(gs[0, :])
win = defaultdict(Counter)
for r in P:
    s = num(r['start_bp']); e = num(r['end_bp']) or s
    win[r['chromosome']][int((s + e) / 2) // 1_000_000] += 1
vals = sorted(v for c in win.values() for v in c.values())
vmax = vals[int(0.98 * len(vals))]
cmap = plt.get_cmap('YlGnBu')
maxlen = max(LEN.values()) / 1e6
for i, c in enumerate(CHR):
    y = len(CHR) - 1 - i
    for w in range(int(LEN[c] / 1e6) + 1):
        v = win[c].get(w, 0)
        ax.add_patch(Rectangle((w, y - 0.30), 1, 0.60, color=cmap(min(1, v / vmax)) if v else '#f2f2ef', lw=0))
    ax.add_patch(Rectangle((0, y - 0.30), LEN[c] / 1e6, 0.60, fill=False, lw=0.45, ec='#666'))
    for w in range(int(LEN[c] / 1e6) + 1):          # gene-poor marker strip
        if dens[c].get(w, 0) <= cut:
            ax.add_patch(Rectangle((w, y - 0.46), 1, 0.11, color='#8d6e63', lw=0))
    for h in H:
        if h['chromosome'] == c:
            ax.add_patch(Rectangle((h['s'] / 1e6, y + 0.33), (h['e'] - h['s']) / 1e6, 0.15, color=RED, lw=0))
    for g in CG:
        if g['chromosome'] == c:
            ax.plot([int(g['position'].split('-')[0]) / 1e6], [y + 0.60], marker='v', ms=2.1, color='#111', mew=0)
    ax.text(-1, y, c, ha='right', va='center', fontsize=6.8)
ax.set_xlim(-1.5, maxlen + 1); ax.set_ylim(-1.2, len(CHR) + 1.1)
ax.set_yticks([]); ax.spines['left'].set_visible(False)
ax.set_xlabel('Position on Wm82.a4 (Mb)')
sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, vmax))
cb = fig.colorbar(sm, ax=ax, fraction=0.016, pad=0.008); cb.set_label('Records per 1-Mb window', fontsize=7); cb.ax.tick_params(labelsize=6)
leg = [(RED, f'QTL hotspot (n = {len(H)})'), ('#8d6e63', 'gene-poor window'), (None, f'▼ cloned gene (n = {len(CG)})')]
x0 = 0.0
for col, lab in leg:
    if col:
        ax.add_patch(Rectangle((x0, len(CHR) + 0.32), 1.6, 0.22, color=col, lw=0))
        ax.text(x0 + 2.2, len(CHR) + 0.43, lab, va='center', fontsize=6.2)
        x0 += 15
    else:
        ax.text(x0, len(CHR) + 0.43, lab, va='center', fontsize=6.2)
ax.set_title('a', loc='left', fontweight='bold', fontsize=10, x=-0.035)

ax = fig.add_subplot(gs[1, 0])
order = ['SoyBase', 'Literature', 'SSBP', 'SoyOmics', 'Meta-QTL']
typ = defaultdict(Counter)
for r in L:
    t = 'meta-QTL' if r['record_type'] == 'meta-QTL' else 'GWAS' if 'GWAS' in r['record_type'] else 'QTL'
    typ[SRC.get(r['source'], r['source'])][t] += 1
left = [0] * len(order)
for t, col in (('QTL', GREEN), ('GWAS', BLUE), ('meta-QTL', VIOLET)):
    v = [typ[s][t] for s in order]
    ax.barh(range(len(order)), v, left=left, color=col, label=t, height=0.62)
    left = [a + b for a, b in zip(left, v)]
st = A['A_sources']['studies']
for i, (s, v) in enumerate(zip(order, left)):
    n = st.get(s, 0)
    ax.text(v + 70, i, f"{v:,}\n{n} stud{'y' if n == 1 else 'ies'}", va='center', fontsize=5.8)
ax.set_yticks(range(len(order)))
ax.set_yticklabels(['SoyBase', 'Literature\n(recovered)', 'SSBP', 'SoyOmics', 'Published\nmeta-QTL'], fontsize=7)
ax.invert_yaxis(); ax.set_xlabel('Records'); ax.legend(frameon=False, fontsize=6.5, loc='lower right')
ax.set_xlim(0, max(left) * 1.5)
ax.set_title('b', loc='left', fontweight='bold', fontsize=10, x=-0.40)

ax = fig.add_subplot(gs[1, 1])
q = list(csv.DictReader(open(D / 'qtl.csv')))
cat = Counter(r['trait'] for r in q)
items = [(k, v) for k, v in cat.most_common() if k != 'Other'] + [('Other', cat.get('Other', 0))]
ax.barh(range(len(items)), [v for _, v in items], height=0.68,
        color=[GREY if k == 'Other' else GREEN for k, _ in items])
ax.set_yticks(range(len(items))); ax.set_yticklabels([k for k, _ in items], fontsize=6.2)
ax.invert_yaxis(); ax.set_xlabel('QTL and GWAS records')
for i, (_, v) in enumerate(items):
    ax.text(v + 30, i, f'{v:,}', va='center', fontsize=5.8)
ax.set_xlim(0, max(v for _, v in items) * 1.24)
ax.set_title('c', loc='left', fontweight='bold', fontsize=10, x=-0.58)
save(fig, 'Figure2')

# =================================================================== Figure 3
fig = plt.figure(figsize=(7.2, 7.0))
gs = fig.add_gridspec(3, 3, height_ratios=[1, 1, 1.05], hspace=0.62, wspace=0.52)

ax = fig.add_subplot(gs[0, :])
c = 'Gm06'
xs = list(range(int(LEN[c] / 1e6) + 1))
ax.fill_between(xs, [dens[c].get(w, 0) for w in xs], color='#cfd8dc', lw=0, label='genes per Mb')
ax.plot(xs, [win[c].get(w, 0) for w in xs], color=RED, lw=0.9, label='records per Mb')
ax.axhline(cut, color='#8d6e63', lw=0.7, ls='--')
ax.text(xs[-1], cut + 3, 'median gene density', ha='right', fontsize=6, color='#8d6e63')
ax.set_xlabel(f'{c} (Mb)'); ax.set_ylabel('count per Mb'); ax.legend(frameon=False, fontsize=6.5, ncol=2)
ax.set_title('a', loc='left', fontweight='bold', fontsize=10, x=-0.035)

ax = fig.add_subplot(gs[1, 0])
F = S['S1_gene_poor_fraction']
labs = ['all genes', 'QTL (biparental)', 'GWAS associations', 'meta-QTL (this study)', 'published meta-QTL', 'cloned genes']
sh = ['genes', 'QTL', 'GWAS', 'meta-QTL\nhere', 'meta-QTL\npublished', 'cloned\ngenes']
v = [F[k][2] * 100 for k in labs]
ax.bar(range(len(v)), v, color=[GREY, GREEN, BLUE, VIOLET, '#7fb069', '#111'], width=0.66)
ax.axhline(S['S1_setup']['gene_poor_fraction'] * 100, color=RED, lw=0.8, ls='--')
ax.text(len(v) - 0.4, S['S1_setup']['gene_poor_fraction'] * 100 + 1.5, 'half the genome', ha='right', fontsize=6, color=RED)
for i, y in enumerate(v):
    ax.text(i, y + 0.8, f'{y:.1f}', ha='center', fontsize=6)
ax.set_xticks(range(len(v))); ax.set_xticklabels(sh, fontsize=5.6)
ax.set_ylabel('% in gene-poor windows'); ax.set_ylim(0, 58)
ax.set_title('b', loc='left', fontweight='bold', fontsize=10, x=-0.42)

ax = fig.add_subplot(gs[1, 1])
W = S['S1_qtl_interval_Mb']
ks = ['gene-rich', 'gene-poor']
ax.bar([0, 1], [W[k]['median'] for k in ks], color=[GREEN, '#8d6e63'], width=0.55)
for i, k in enumerate(ks):
    ax.text(i, W[k]['median'] + 0.12, f"{W[k]['median']:.2f} Mb\n(n = {W[k]['n']:,})", ha='center', fontsize=6)
ax.set_xticks([0, 1]); ax.set_xticklabels(['gene-rich', 'gene-poor'], fontsize=7)
ax.set_ylabel('median QTL interval (Mb)'); ax.set_ylim(0, max(W[k]['median'] for k in ks) * 1.42)
ax.set_title('c', loc='left', fontweight='bold', fontsize=10, x=-0.45)

ax = fig.add_subplot(gs[1, 2])
Cc, Dd = A['C_cloned_genes'], A['D_wgd_duplicated_hotspots']
tests = [('cloned genes\nin hotspots', Cc['hotspots_with_cloned_gene'], Cc['expected_uniform_null_mean'], Cc['expected_random_mean'], Cc['p_uniform_null'], Cc['p_empirical']),
         ('hotspots on\nduplicates', Dd['hotspots_in_a_duplicated_pair'], Dd['expected_uniform_null_mean'], Dd['expected_random_mean'], Dd['p_uniform_null'], Dd['p_empirical']),
         ('cloned genes\nin meta-QTL', V['metaqtl_containing_a_cloned_gene'], V['expected_uniform_null_mean'], V['random_expectation_mean'], V['p_uniform_null'], V['p_empirical'])]
x = range(len(tests))
ax.bar([i - 0.26 for i in x], [t[1] / t[2] for t in tests], width=0.25, color=RED, label='uniform null')
ax.bar([i + 0.02 for i in x], [t[1] / t[3] for t in tests], width=0.25, color=GREY, label='matched null')
ax.axhline(1, color='#333', lw=0.7)
for i, t in enumerate(tests):
    ax.text(i - 0.26, t[1] / t[2] + 0.06, f'P={t[4]:g}', ha='center', fontsize=5.4, rotation=90, va='bottom')
    ax.text(i + 0.02, t[1] / t[3] + 0.06, f'P={t[5]:g}', ha='center', fontsize=5.4, rotation=90, va='bottom')
ax.set_xticks(list(x)); ax.set_xticklabels([t[0] for t in tests], fontsize=5.6)
ax.set_ylabel('observed / expected'); ax.set_ylim(0, 3.6); ax.legend(frameon=False, fontsize=6, loc='upper right')
ax.set_title('d', loc='left', fontweight='bold', fontsize=10, x=-0.45)

ax = fig.add_subplot(gs[2, :])
TC = list(csv.DictReader(open(M / 'tables/trait_colocation.csv')))
TC = [r for r in TC if r.get('expected_uniform')]
TC.sort(key=lambda r: -float(r['observed']) / max(0.1, float(r['expected_uniform'])))
xs = range(len(TC))
ax.bar([i - 0.2 for i in xs], [float(r['observed']) / max(0.1, float(r['expected_uniform'])) for r in TC], width=0.38, color=RED, label='uniform null')
ax.bar([i + 0.2 for i in xs], [float(r['observed']) / max(0.1, float(r['expected'])) for r in TC], width=0.38, color=GREY, label='label-shuffled null')
ax.axhline(1, color='#333', lw=0.7)
nsig_u = sum(1 for r in TC if float(r['p_uniform']) < 0.05)
ax.set_xticks([]); ax.set_xlabel(f'{len(TC)} pairs of trait categories, ordered by the uniform-null ratio')
ax.set_ylabel('observed / expected\nco-located meta-QTL')
ax.legend(frameon=False, fontsize=6.5, ncol=2, loc='upper right')
ax.text(0.5, ax.get_ylim()[1] * 0.86, f'{nsig_u} of {len(TC)} pairs significant under the uniform null, 0 under the label-shuffled null', fontsize=6.5)
ax.set_title('e', loc='left', fontweight='bold', fontsize=10, x=-0.035)
save(fig, 'Figure3')

# =================================================================== Figure 4
fig = plt.figure(figsize=(7.2, 3.4))
gs = fig.add_gridspec(1, 3, width_ratios=[1, 1.1, 1.35], wspace=0.75)
ax = fig.add_subplot(gs[0, 0])
inp = sorted((num(r['end_bp']) - num(r['start_bp'])) / 1e6 for r in P
             if r['record_type'] == 'QTL' and num(r['end_bp']) and num(r['end_bp']) > num(r['start_bp']))
out = sorted(float(r['ci_kb']) / 1000 for r in MQ)
import math
bins = [10 ** x for x in [i / 6 for i in range(-18, 13)]]
ax.hist(inp, bins=bins, color=GREY, label=f'input QTL intervals (n = {len(inp):,})')
ax.hist(out, bins=bins, color=VIOLET, alpha=0.85, label=f'meta-QTL (n = {len(out):,})')
ax.set_xscale('log'); ax.set_xlabel('interval width (Mb)'); ax.set_ylabel('count')
ax.legend(frameon=False, fontsize=5.6, loc='upper right')
ax.text(0.03, 0.70, f'median {inp[len(inp)//2]:.2f} Mb\n→ {out[len(out)//2]*1000:.0f} kb', transform=ax.transAxes,
        ha='left', fontsize=6.5)
ax.set_title('a', loc='left', fontweight='bold', fontsize=10, x=-0.26)

ax = fig.add_subplot(gs[0, 1])
cc = Counter(r['trait_category'] for r in MQ)
it = [(k, v) for k, v in cc.most_common() if k != 'Other'] + ([('Other', cc['Other'])] if 'Other' in cc else [])
ax.barh(range(len(it)), [v for _, v in it], color=[GREY if k == 'Other' else VIOLET for k, _ in it], height=0.68)
ax.set_yticks(range(len(it))); ax.set_yticklabels([k for k, _ in it], fontsize=5.8); ax.invert_yaxis()
ax.set_xlabel('meta-QTL')
for i, (_, v) in enumerate(it):
    ax.text(v + 1.5, i, str(v), va='center', fontsize=5.6)
ax.set_xlim(0, max(v for _, v in it) * 1.2)
ax.set_title('b', loc='left', fontweight='bold', fontsize=10, x=-0.70)

ax = fig.add_subplot(gs[0, 2])
SH = list(csv.DictReader(open(M / 'tables/discovery_shortlist.csv')))[:12]
y = range(len(SH))
ax.barh(list(y), [int(r['n_studies']) for r in SH], color=GREEN, height=0.6)
for i, r in enumerate(SH):
    ax.text(int(r['n_studies']) + 0.25, i, f"{r['gene']}  {r['protein'].split(';')[0][:30]}", va='center', fontsize=4.8)
ax.set_yticks(list(y))
ax.set_yticklabels([f"{r['locus'].replace(' Mb', '')}" for r in SH], fontsize=4.9)
ax.invert_yaxis(); ax.set_xlabel('independent studies')
ax.set_xlim(0, max(int(r['n_studies']) for r in SH) * 3.4)
ax.set_title('c', loc='left', fontweight='bold', fontsize=10, x=-0.06)
save(fig, 'Figure4')
