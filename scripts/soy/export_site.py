"""Curated soybean records (data/curated/loci.csv) -> the website's data files.

public/data/qtl.csv          QTL + GWAS associations (WheatQTLdb schema + record_type, placement, published position)
public/data/metaqtl.csv      published meta-QTL
public/data/epistatic.csv    header only (no epistatic pairs compiled yet)
public/data/publications.csv one row per study with records, plus the screened catalogue
public/data/candidate_genes.csv  Glyma gene ids reported as candidates
public/data/multitrait_within_study.csv  loci reported for >= 2 trait categories in one study
public/data/news.csv, maps.csv
public/data/pgdd_qtl_index.tsv.gz  gene -> overlapping records, for PGDD Locus Search (PlantQTLome)
"""
import csv, gzip, json, os, re, sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).parent))
from traits import category  # noqa: E402

CUR = ROOT / 'data/curated'
OUT = ROOT / 'public/data'
OUT.mkdir(parents=True, exist_ok=True)
SPECIES = 'Glycine max'

rows = list(csv.DictReader(open(CUR / 'loci.csv')))  # machine-extracted loci enter loci.csv via build_records (filtered)

# SoyBase trait shorthand -> full name (shown in the Parameter column; the original string stays in trait_original)
ABBR = {
    'sclero': 'Sclerotinia stem rot (white mould) resistance', 'phytoph': 'Phytophthora root and stem rot resistance',
    'bsr': 'Brown stem rot resistance', 'scn': 'Soybean cyst nematode resistance', 'sds': 'Sudden death syndrome resistance',
    'fe effic': 'Iron efficiency', 'rag': 'Soybean aphid resistance (Rag)', 'wue': 'Water use efficiency',
    'rhizoc root and hypocot rot': 'Rhizoctonia root and hypocotyl rot', 'jav root-knot nematode': 'Javanese root-knot nematode resistance',
}


def full_trait(t):
    return ABBR.get((t or '').strip().lower(), t)


GWAS_TYPES = {'GWAS', 'GWAS association', 'GWAS interval', 'GWAS in biparental RILs'}


def doi_url(d):
    d = (d or '').strip()
    if not d:
        return ''
    if d.startswith('http'):
        return d
    return f'https://doi.org/{d}'


def pos(r):
    s, e, p = r.get('start_bp'), r.get('end_bp'), r.get('peak_bp')
    try:
        s = int(float(s)) if s else None
        e = int(float(e)) if e else None
        p = int(float(p)) if p else None
    except ValueError:
        return ''
    if s and e and e > s:
        return f'{s}-{e}'
    return str(p or s or '')


def published(r):
    a = r.get('published_assembly') or ''
    c = r.get('published_chromosome') or ''
    if r.get('published_start'):
        s = r['published_start'].split('.')[0]
        e = (r.get('published_end') or '').split('.')[0]
        return f"{c}:{s}{'-' + e if e and e != s else ''} ({a})" if c else ''
    if r.get('start_cM') or r.get('peak_cM'):
        cm = f"{r.get('start_cM')}-{r.get('end_cM')}" if r.get('start_cM') and r.get('end_cM') else (r.get('peak_cM') or r.get('start_cM'))
        return f"{r.get('genetic_map') or 'map'} LG {r.get('linkage_group')}: {cm} cM"
    return ''


def method(r):
    m = (r.get('method') or '').strip()
    t = r['record_type']
    if t in GWAS_TYPES:
        return m if m and 'gwas' in m.lower() else (f'GWAS ({m})' if m else 'GWAS')
    return m or ('QTL mapping' if t == 'QTL' else t)


QF = ['id', 'species', 'trait', 'parameter', 'cross', 'population', 'method', 'qtl_name', 'chromosome',
      'position_interval', 'associated_markers', 'pve', 'candidate_gene', 'reference', 'doi', 'year', 'source_file',
      'treatment', 'multi_trait', 'n_traits', 'record_type', 'lod', 'p_value', 'additive_effect', 'placement',
      'published_position', 'source_url', 'evidence']
MF = ['id', 'species', 'trait', 'parameter', 'mqtl_name', 'chromosome', 'position_interval', 'associated_markers',
      'pve', 'candidate_gene', 'reference', 'doi', 'year', 'source_file', 'placement', 'published_position']

# multi-trait: same locus (study + chromosome + markers/position) with >= 2 categories
loc_cats = defaultdict(set)
for r in rows:
    k = (r.get('doi') or r.get('collection'), r['chromosome'], r.get('markers') or pos(r))
    loc_cats[k].add(category(r['trait'], r.get('trait_original', '')))

qtl, mq = [], []
cand = Counter()
for r in rows:
    cat = category(r['trait'], r.get('trait_original', ''))
    k = (r.get('doi') or r.get('collection'), r['chromosome'], r.get('markers') or pos(r))
    n = len(loc_cats[k])
    chrom = r['chromosome'] if r.get('start_bp') or r.get('peak_bp') else (r['chromosome'] or r.get('published_chromosome') or '')
    common = dict(
        species=SPECIES, trait=cat, parameter=full_trait(r['trait'] or r.get('trait_original')),
        chromosome=chrom if re.match(r'^Gm\d\d$', chrom or '') else '',
        position_interval=pos(r), associated_markers=(r.get('markers') or '').replace(';', ', '),
        pve=r.get('pve', ''), candidate_gene=r.get('candidate_gene', ''), reference=r.get('reference', ''),
        doi=doi_url(r.get('doi')), year=r.get('year', ''),
        source_file=r['source'] + (f" ({r['collection']})" if r.get('collection') else ''),
        placement=r.get('placement', ''), published_position=published(r),
    )
    for g in re.findall(r'Glyma\.\d{2}G\d{6}', r.get('candidate_gene') or ''):
        cand[(g, r['record_id'])] += 1
    if r['record_type'] == 'meta-QTL':
        mq.append(dict(id=r['record_id'], mqtl_name=r['locus_name'], **common))
    else:
        qtl.append(dict(
            id=r['record_id'], cross=r.get('population', ''), population=r.get('population_size', ''),
            method=method(r), qtl_name=r['locus_name'], treatment=r.get('environment', ''),
            multi_trait='yes' if n >= 2 else 'no', n_traits=n, record_type='GWAS' if r['record_type'] in GWAS_TYPES else 'QTL',
            lod=r.get('lod', ''), p_value=r.get('p_value', ''), additive_effect=r.get('additive_effect', ''),
            source_url=r.get('source_url', ''), evidence=r.get('evidence_locator', ''), **common))


def write(name, fields, data):
    with open(OUT / name, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction='ignore')
        w.writeheader()
        w.writerows(data)


write('qtl.csv', QF, qtl)
write('metaqtl.csv', MF, mq)
write('epistatic.csv', ['id', 'species', 'trait', 'parameter', 'cross', 'population', 'method', 'qtl1', 'chromosome1',
                        'position_interval1', 'markers1', 'qtl2', 'chromosome2', 'position_interval2', 'markers2',
                        'lod', 'pve', 'reference', 'doi', 'year', 'source_file'], [])

# publications: every study behind a record, plus the screened catalogue
import openpyxl  # noqa: E402
wb = openpyxl.load_workbook(os.path.expanduser('~/Documents/projects/Soybean_QTL_Research_Database_2026-11-04.xlsx'), read_only=True)
it = wb['Publications'].iter_rows(values_only=True)
h = next(it)
cat_pubs = [dict(zip(h, v)) for v in it]
by_doi = defaultdict(list)
for r in qtl + mq:
    key = (r['doi'] or r['reference']).lower()
    by_doi[key].append(r)
pubs, seen = [], set()
i = 0
for key, recs in sorted(by_doi.items(), key=lambda kv: -len(kv[1])):
    if not key:
        continue
    i += 1
    r0 = recs[0]
    m = re.match(r'^(.*?)\((\d{4})\)\s*(.*)$', r0['reference'] or '')
    pubs.append(dict(id=f'P{i:04d}', doi=r0['doi'], title=(m.group(3) if m else r0['reference']).strip(),
                     authors=(m.group(1).strip() if m else ''), journal='', year=r0['year'], type='research article',
                     publisher='', citations='', records=len(recs),
                     record_types=', '.join(sorted({x.get('record_type', 'meta-QTL') for x in recs})),
                     species=SPECIES, top_trait=Counter(x['trait'] for x in recs).most_common(1)[0][0], url=r0['doi']))
    seen.add(re.sub(r'^https?://(dx\.)?doi\.org/', '', r0['doi']).lower())
for p in cat_pubs:
    d = (p.get('doi') or '').lower()
    if not d or d in seen:
        continue
    i += 1
    seen.add(d)
    pubs.append(dict(id=f'P{i:04d}', doi=doi_url(p['doi']), title=p.get('title') or '', authors=p.get('authors') or '',
                     journal=p.get('journal') or '', year=p.get('year') or '', type=p.get('publication_type') or '',
                     publisher='', citations='', records=0, record_types='', species=SPECIES, top_trait='',
                     url=doi_url(p['doi'])))
write('publications.csv', ['id', 'doi', 'title', 'authors', 'journal', 'year', 'type', 'publisher', 'citations',
                           'records', 'record_types', 'species', 'top_trait', 'url'], pubs)

# within-study multi-trait loci
mt = []
grp = defaultdict(list)
for r in qtl:
    if r['multi_trait'] == 'yes':
        grp[(r['doi'] or r['source_file'], r['chromosome'], r['associated_markers'] or r['position_interval'])].append(r)
for j, ((d, c, m), recs) in enumerate(sorted(grp.items(), key=lambda kv: (kv[0][1], kv[0][2])), 1):
    mt.append(dict(mt_id=f'MT{j:04d}', species=SPECIES, chromosome=c, associated_markers=recs[0]['associated_markers'],
                   position_interval=recs[0]['position_interval'], n_traits=len({x['parameter'] for x in recs}),
                   traits='; '.join(sorted({x['parameter'] for x in recs})), categories='; '.join(sorted({x['trait'] for x in recs})),
                   n_records=len(recs), qtl_names='; '.join(sorted({x['qtl_name'] for x in recs}))[:300],
                   method=recs[0]['method'], reference=recs[0]['reference'], doi=recs[0]['doi'], year=recs[0]['year'],
                   record_ids=';'.join(x['id'] for x in recs)))
write('multitrait_within_study.csv', ['mt_id', 'species', 'chromosome', 'associated_markers', 'position_interval',
                                      'n_traits', 'traits', 'categories', 'n_records', 'qtl_names', 'method', 'reference',
                                      'doi', 'year', 'record_ids'], mt)

# candidate genes reported by studies
cg = []
rec_by_id = {r['id']: r for r in qtl + mq}
for j, (g, rid) in enumerate(sorted(cand), 1):
    r = rec_by_id.get(rid, {})
    m = re.match(r'Glyma\.(\d{2})G', g)
    cg.append(dict(id=f'CG{j:04d}', gene=g, gene_type='Glyma (Wm82.a4)', chromosome=f'Gm{m.group(1)}', position='',
                   trait=r.get('trait', ''), qtl_name=r.get('qtl_name') or r.get('mqtl_name', ''), records=1,
                   record_types=r.get('record_type', 'meta-QTL'), reference=r.get('reference', ''), doi=r.get('doi', '')))
write('candidate_genes.csv', ['id', 'gene', 'gene_type', 'chromosome', 'position', 'trait', 'qtl_name', 'records',
                              'record_types', 'reference', 'doi'], cg)

write('news.csv', ['date', 'title', 'summary', 'link'], [dict(
    date='2026-12-24', title='SoybeanQTLdb v1.0',
    summary=f'First release: {len(qtl):,} QTL and GWAS records and {len(mq):,} meta-QTL on the Wm82.a4 reference, '
            'linked to gene expression and to PGDD 2.0 synteny.', link='')])
maps = []
for d in sorted((ROOT / 'data/raw/legumeinfo/maps').glob('*')):
    lg = list(d.glob('*lg.tsv*'))
    mk = list(d.glob('*mrk.tsv*'))
    if not lg:
        continue
    op = gzip.open if str(lg[0]).endswith('.gz') else open
    lgs = [l.split('\t') for l in op(lg[0], 'rt') if l.strip() and not l.startswith('#')]
    nm = sum(1 for l in (gzip.open if str(mk[0]).endswith('.gz') else open)(mk[0], 'rt') if l.strip() and not l.startswith('#')) if mk else ''
    tot = sum(float(x[1]) for x in lgs if len(x) > 1 and re.match(r'^[\d.]+$', x[1]))
    m = re.match(r'(.+?)\.map\.(.+?)_(\d{4})$', d.name)
    maps.append(dict(map_id=d.name, name=d.name.replace('.map.', ' - '), source='SoyBase / LIS datastore', species=SPECIES,
                     population=(m.group(1).replace('_x_', ' x ') if m else ''), n_linkage_groups=len(lgs), n_loci=nm,
                     length_cm=round(tot, 1), marker_types='', year=(m.group(3) if m else ''), reference='', doi='',
                     url=f'https://data.legumeinfo.org/Glycine/max/maps/{d.name}/'))
write('maps.csv', ['map_id', 'name', 'source', 'species', 'population', 'n_linkage_groups', 'n_loci', 'length_cm',
                   'marker_types', 'year', 'reference', 'doi', 'url'], maps)

# gene -> records index for PGDD Locus Search
genes = defaultdict(list)
for line in gzip.open(ROOT / 'data/raw/annotation/glyma.Wm82.gnm4.ann1.T8TQ.gene_models_main.bed.gz', 'rt'):
    f = line.split('\t')
    m = re.search(r'\.Gm(\d+)$', f[0])
    if m:
        genes[f'Gm{m.group(1)}'].append((int(f[1]), int(f[2]), re.sub(r'^.*ann1\.', '', f[6].strip())))
for c in genes:
    genes[c] = sorted(set(genes[c]))
import bisect  # noqa: E402
n_idx = 0
with gzip.open(OUT / 'pgdd_qtl_index.tsv.gz', 'wt') as f:
    f.write('pgdd_gene\tgene\trecord_id\trecord_type\ttrait_category\ttrait\tchromosome\tstart\tend\treference\tdoi\n')
    for r in qtl + mq:
        if not r['chromosome'] or not r['position_interval']:
            continue
        a, _, b = r['position_interval'].partition('-')
        s, e = int(a), int(b or a)
        if e - s > 5_000_000:  # too wide to call a gene "inside" it
            continue
        lst = genes.get(r['chromosome'], [])
        starts = [x[0] for x in lst]
        k = max(0, bisect.bisect_left(starts, s - 200_000))
        for gs, ge, g in lst[k:]:
            if gs > e:
                break
            if ge >= s:
                f.write(f"Glyma_{g}.1\t{g}\t{r['id']}\t{r.get('record_type', 'meta-QTL')}\t{r['trait']}\t{r['parameter']}\t"
                        f"{r['chromosome']}\t{s}\t{e}\t{r['reference']}\t{r['doi']}\n")
                n_idx += 1

placed = sum(1 for r in qtl if r['position_interval'] and r['chromosome'])
print(f"qtl.csv {len(qtl):,} ({placed:,} placed on Wm82.a4; {sum(r['record_type']=='GWAS' for r in qtl):,} GWAS), "
      f"metaqtl {len(mq):,}, publications {len(pubs):,} ({sum(1 for p in pubs if p['records']):,} with records), "
      f"multi-trait loci {len(mt):,}, candidate genes {len(cg):,}, maps {len(maps)}, PGDD gene-record links {n_idx:,}")
print(Counter(r['trait'] for r in qtl + mq).most_common())
