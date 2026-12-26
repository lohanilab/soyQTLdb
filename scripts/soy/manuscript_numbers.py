"""Every number quoted in the manuscript, computed from the built database and the analysis outputs.

Run after a rebuild and print the result beside the manuscript: each line is a number the text claims, so a
changed figure is visible rather than silently stale. Writes manuscript/numbers.json.
"""
import csv, json, re
from collections import Counter
from pathlib import Path

csv.field_size_limit(10**9)
ROOT = Path(__file__).resolve().parents[2]
D, C, M = ROOT / 'public/data', ROOT / 'data/curated', ROOT / 'manuscript'
n = {}


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


L = list(csv.DictReader(open(C / 'loci.csv')))
q = list(csv.DictReader(open(D / 'qtl.csv')))
mq = list(csv.DictReader(open(D / 'metaqtl.csv')))
pub = list(csv.DictReader(open(D / 'publications.csv')))
MQ = list(csv.DictReader(open(C / 'metaqtl_denovo.csv')))
A = json.load(open(M / 'analyses.json'))
S = json.load(open(M / 'synthesis.json'))
V = json.load(open(M / 'discovery.json'))
SH = list(csv.DictReader(open(M / 'tables/discovery_shortlist.csv')))
TC = list(csv.DictReader(open(M / 'tables/trait_colocation.csv')))
hs = json.load(open(D / 'hotspots_summary.json'))
ex = json.load(open(D / 'expression/meta.json'))

n['records_total'] = len(q)
n['records_QTL'] = sum(1 for r in q if r['record_type'] == 'QTL')
n['records_GWAS'] = sum(1 for r in q if r['record_type'] == 'GWAS')
n['records_placed'] = sum(1 for r in q if r['position_interval'])
n['loci_rows_all'] = len(L)
n['placed_all_incl_metaqtl'] = sum(1 for r in L if r['start_bp'])
n['pct_placed'] = round(100 * n['placed_all_incl_metaqtl'] / len(L), 1)
key = lambda r: (r['doi'] or r['reference'] or '').lower()
n['studies_with_records'] = len({key(r) for r in q + mq if key(r)})
n['publications_catalogue'] = len(pub)
n['publications_with_records'] = sum(1 for r in pub if r['records'] not in ('', '0'))
yrs = [int(r['year']) for r in q if r['year'].isdigit()]
n['year_min'], n['year_max'] = min(yrs), max(yrs)
n['published_metaqtl'] = len(mq)
n['map_loci'] = sum(1 for _ in open(D / 'map_loci.csv')) - 1
n['maps'] = sum(1 for _ in open(D / 'maps.csv')) - 1
n['cloned_genes'] = sum(1 for _ in open(D / 'cloned_genes.csv')) - 1
n['cloned_genes_placed'] = A['C_cloned_genes']['cloned_genes_placed']
n['multitrait_within_study'] = sum(1 for _ in open(D / 'multitrait_within_study.csv')) - 1
n['records_with_pve'] = sum(1 for r in q if r['pve'])
n['records_with_lod'] = sum(1 for r in q if r['lod'])
n['records_with_markers'] = sum(1 for r in q if r['associated_markers'])
n['trait_strings'] = len({(r['parameter'] or r['trait']) for r in q})

SRC = {'SoyBase': 'SoyBase', 'SoyOmics': 'SoyOmics', 'SSBP': 'SSBP', 'Literature (auto)': 'Literature',
       'Literature': 'Literature', 'Published meta-QTL': 'Meta-QTL', 'Meta-QTL paper input': 'Literature'}
n['records_by_source'] = Counter(SRC.get(r['source'], r['source']) for r in L)
n['studies_by_source'] = A['A_sources']['studies']
n['studies_total'] = A['A_sources']['studies_total']
n['studies_only_in_source'] = A['A_sources']['studies_only_in_source']
n['soybase_studies_also_elsewhere'] = A['A_sources']['soybase_studies_also_elsewhere']
lit_only = A['A_sources']['studies_only_in_source'].get('Literature', 0)
n['pct_studies_added_by_literature'] = round(100 * lit_only / max(1, A['A_sources']['studies_total'] - lit_only))
n['auto_loci'] = sum(1 for r in L if r['source'] == 'Literature (auto)')
n['auto_papers'] = len({r['doi'] for r in L if r['source'] == 'Literature (auto)' and r['doi']})
n['records_by_trait_category'] = Counter(r['trait'] for r in q)

pl = Counter(r['placement'].split(' (')[0] for r in L if r['start_bp'])
n['placement'] = pl
n['placed_by_marker'] = sum(v for k, v in pl.items() if 'marker' in k)
n['placed_by_lift'] = sum(v for k, v in pl.items() if k.startswith('lifted') or 'anchor' in k)
n['placed_published_a4'] = pl.get('published on a4', 0)
n['placed_by_cM'] = sum(v for k, v in pl.items() if 'cM' in k)
n['flagged'] = sum(1 for r in L if r['placement_flag'] and r['placement_flag'] != 'machine-extracted')

iv = sorted((f(r['end_bp']) - f(r['start_bp'])) / 1e6 for r in L
            if r['start_bp'] and r['end_bp'] and f(r['end_bp']) > f(r['start_bp']) and r['record_type'] != 'meta-QTL')
n['interval_records'] = len(iv)
n['interval_median_Mb'] = round(iv[len(iv) // 2], 2)
ivq = sorted((f(r['end_bp']) - f(r['start_bp'])) / 1e6 for r in L
             if r['record_type'] == 'QTL' and r['start_bp'] and r['end_bp'] and f(r['end_bp']) > f(r['start_bp']))
n['qtl_interval_records'] = len(ivq)
n['qtl_interval_median_Mb'] = round(ivq[len(ivq) // 2], 2)

pa = ROOT / 'data/literature/paper_assembly.tsv'
if pa.exists():
    rows = list(csv.DictReader(open(pa), delimiter='\t'))
    n['papers_scanned'] = len(rows)
    n['papers_assigned_assembly'] = sum(1 for r in rows if r['assembly'])
    n['assembly_assignments'] = Counter(r['assembly'] for r in rows if r['assembly'])

n['hotspots'] = {k: hs[k] for k in ('n_hotspots', 'n_sig_windows', 'threshold_studies', 'genome_fraction',
                                    'fraction_records_in_hotspots', 'records_placed', 'studies_placed',
                                    'null_mean', 'null_p99', 'n_perm', 'fdr')}
n['hotspot_sources'] = A['A_hotspots']

n['metaqtl'] = {'n': len(MQ), 'observations': sum(int(r['n_observations']) for r in MQ),
                'median_ci_kb': round(sorted(float(r['ci_kb']) for r in MQ)[len(MQ) // 2], 1),
                'mean_ci_kb': round(sum(float(r['ci_kb']) for r in MQ) / len(MQ), 1),
                'min_ci_kb': min(float(r['ci_kb']) for r in MQ), 'max_ci_kb': max(float(r['ci_kb']) for r in MQ),
                'by_category': Counter(r['trait_category'] for r in MQ)}
genes_per = sorted(int(r['n_genes']) for r in csv.DictReader(open(M / 'tables/metaqtl_candidates.csv')) if r['rank'] == '1')
n['metaqtl']['median_genes_per_interval'] = genes_per[len(genes_per) // 2] if genes_per else None

n['landscape'] = S['S1_setup'] | {'fraction_gene_poor': S['S1_gene_poor_fraction'], 'qtl_width': S['S1_qtl_interval_Mb']}
n['tests'] = {
    'cloned_in_hotspots': A['C_cloned_genes'],
    'hotspots_duplicated': {k: v for k, v in A['D_wgd_duplicated_hotspots'].items() if k != 'pair_list'},
    'cloned_in_metaqtl': V['validation'],
    'trait_colocation': {'pairs': len(TC), 'sig_uniform': sum(1 for r in TC if r.get('p_uniform') and float(r['p_uniform']) < 0.05),
                         'sig_matched_q05': sum(1 for r in TC if float(r['q']) < 0.05),
                         'min_q': min(float(r['q']) for r in TC),
                         'max_ratio_uniform': max(float(r['observed']) / max(0.1, float(r['expected_uniform'])) for r in TC if r.get('expected_uniform')),
                         'max_ratio_matched': max(float(r['ratio']) for r in TC if r['ratio'])},
    'protein_oil': {k: v for k, v in S.get('S3_protein_oil', {}).items() if k != 'pairs'},
    'metaqtl_duplicated': {k: v for k, v in S.get('S4_wgd_metaqtl', {}).items()},
}
n['expression'] = {k: ex[k] for k in ('n_samples', 'n_genes', 'n_expressed') if k in ex}
n['expression']['tissues'] = len(ex['tissues'])
n['expression']['groups'] = len(ex['groups'])
n['shortlist'] = {'n': len(SH), 'by_category': Counter(r['trait_category'] for r in SH)}
n['candidate_genes_reported'] = sum(1 for _ in open(D / 'candidate_genes.csv')) - 1

json.dump(n, open(M / 'numbers.json', 'w'), indent=1, default=lambda o: dict(o))
print(json.dumps(n, indent=1, default=lambda o: dict(o)))
