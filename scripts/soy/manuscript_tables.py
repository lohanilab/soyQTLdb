"""Tables of the manuscript, written from the built data into manuscript/tables.md.

T1 Where each class of locus falls in the genome.
T2 Meta-QTL per trait category.
T3 The two nulls, side by side.
T4 Shortlist of candidate genes at meta-QTL with no cloned gene (top 15 by number of studies).
"""
import csv, json
from collections import Counter
from pathlib import Path

csv.field_size_limit(10**9)
ROOT = Path(__file__).resolve().parents[2]
M = ROOT / 'manuscript'
N = json.load(open(M / 'numbers.json'))
S = json.load(open(M / 'synthesis.json'))
MQ = list(csv.DictReader(open(ROOT / 'data/curated/metaqtl_denovo.csv')))
SH = list(csv.DictReader(open(M / 'tables/discovery_shortlist.csv')))
out = []

# ----------------------------------------------------------------- Table 1
F = S['S1_gene_poor_fraction']
rows = [('Genes (Wm82.a4 annotation)', 'all genes'), ('QTL, biparental', 'QTL (biparental)'),
        ('GWAS associations', 'GWAS associations'), ('Meta-QTL (this study)', 'meta-QTL (this study)'),
        ('Meta-QTL (published)', 'published meta-QTL'), ('Cloned genes', 'cloned genes')]
out.append("""**Table 1.** Where each class of locus falls in the soybean genome. Gene-poor windows are the 1-Mb
windows at or below the median gene density (%d genes per Mb); they are %.1f%% of the genome and hold
%.1f%% of genes.

| Class of locus | n | In gene-poor windows | %% |
|---|---:|---:|---:|""" % (S['S1_setup']['median_genes_per_Mb'], S['S1_setup']['gene_poor_fraction'] * 100,
                            F['all genes'][2] * 100))
for lab, k in rows:
    a, b, frac = F[k]
    out.append(f'| {lab} | {b:,} | {a:,} | {frac*100:.1f} |')
W = S['S1_qtl_interval_Mb']
out.append(f"""
Median width of a biparental QTL interval: {W['gene-rich']['median']:.2f} Mb in gene-rich windows
(n = {W['gene-rich']['n']:,}) and {W['gene-poor']['median']:.2f} Mb in gene-poor windows
(n = {W['gene-poor']['n']:,}).
""")

# ----------------------------------------------------------------- Table 2
out.append("""**Table 2.** Meta-QTL by trait category. Each meta-QTL is supported by at least three independent
studies; the confidence interval is that of Goffinet and Gerber (2000), with a floor of 100 kb.

| Trait category | Meta-QTL | Observations | Median CI (kb) | Median studies | Narrowest (kb) |
|---|---:|---:|---:|---:|---:|""")
by = {}
for r in MQ:
    by.setdefault(r['trait_category'], []).append(r)
for cat in sorted(by, key=lambda c: (c == 'Other', -len(by[c]))):
    v = by[cat]
    ci = sorted(float(r['ci_kb']) for r in v)
    st = sorted(int(r['n_studies']) for r in v)
    out.append(f"| {cat} | {len(v)} | {sum(int(r['n_observations']) for r in v):,} | "
               f"{ci[len(ci)//2]:.0f} | {st[len(st)//2]} | {ci[0]:.0f} |")
allci = sorted(float(r['ci_kb']) for r in MQ)
out.append(f"| **All** | **{len(MQ)}** | **{sum(int(r['n_observations']) for r in MQ):,}** | "
           f"**{allci[len(allci)//2]:.0f}** | | **{allci[0]:.0f}** |\n")

# ----------------------------------------------------------------- Table 3
T = N['tests']
c, d, v = T['cloned_in_hotspots'], T['hotspots_duplicated'], T['cloned_in_metaqtl']
tc, po, m4 = T['trait_colocation'], T['protein_oil'], T['metaqtl_duplicated']
out.append("""**Table 3.** The same tests under the null customary in the meta-QTL literature (intervals placed
uniformly at random) and under a null that holds the genomic landscape fixed (random intervals matched on
gene density; for tests among meta-QTL, the trait labels are shuffled over the observed positions).

| Test | Observed | Uniform null | *P* | Matched null | *P* |
|---|---:|---:|---:|---:|---:|""")
out.append(f"| Hotspots containing a cloned gene | {c['hotspots_with_cloned_gene']} of {N['hotspots']['n_hotspots']} | "
           f"{c['expected_uniform_null_mean']:.1f} | {c['p_uniform_null']:g} | {c['expected_random_mean']:.1f} | {c['p_empirical']:g} |")
out.append(f"| Hotspots paired on paralogous blocks | {d['hotspots_in_a_duplicated_pair']} of {N['hotspots']['n_hotspots']} | "
           f"{d['expected_uniform_null_mean']:.1f} | {d['p_uniform_null']:g} | {d['expected_random_mean']:.1f} | {d['p_empirical']:g} |")
out.append(f"| Meta-QTL containing a cloned gene | {v['metaqtl_containing_a_cloned_gene']} of {v['intervals_with_genes']} | "
           f"{v['expected_uniform_null_mean']:.1f} | {v['p_uniform_null']:g} | {v['random_expectation_mean']:.1f} | {v['p_empirical']:g} |")
out.append(f"| Trait pairs co-locating (of {tc['pairs']}) | — | — | {tc['sig_uniform']} significant | — | {tc['sig_matched_q05']} significant |")
out.append(f"| Protein and oil meta-QTL co-located | {po['co_located_pairs']} | — | — | {po['expected_random']:.1f} | {po['p_empirical']:g} |")
out.append(f"| Same-trait meta-QTL on paralogous blocks | {m4['pairs_for_the_same_trait']} | — | — | "
           f"{m4['expected_random_mean']:.1f} | {m4['p_empirical']:g} |\n")

# ----------------------------------------------------------------- Table 4
out.append("""**Table 4.** Candidate genes at meta-QTL that contain no cloned gene. The top-ranked gene of the
interval is shown where it is expressed in the trait's tissues, preferentially expressed there and carries
an annotation matching the trait. The 15 best-supported of 45 are listed; the rest are in Supplementary
Table S6.

| Meta-QTL | Interval | Trait category | Studies | Genes | Top-ranked gene | TPM | Annotation |
|---|---|---|---:|---:|---|---:|---|""")
for r in SH[:15]:
    out.append(f"| {r['mqtl_id']} | {r['locus']} | {r['trait_category']} | {r['n_studies']} | {r['n_genes']} | "
               f"{r['gene']} | {r['tpm']} | {r['protein'].split(';')[0][:58]} |")
out.append('')

(M / 'tables.md').write_text('\n'.join(out))
print('\n'.join(out[:14]))
print(f'\nwrote {M / "tables.md"}: {len(out)} lines')
