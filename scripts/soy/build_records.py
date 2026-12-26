"""Compile soybean QTL / GWAS / meta-QTL records on Williams 82 a4 (Wm82.gnm4).

Inputs
  ~/Documents/projects/Soybean_QTL_Research_Database_2026-11-04.xlsx  (SoyOmics QTL + GWAS on ZH13 gnm2,
      primary-literature loci on Wm82.a2, published meta-QTL in cM, publication catalogue, trait map)
  data/raw/legumeinfo/  (SoyBase / LIS datastore: QTL collections in cM with markers, GWAS results by
      marker, genetic maps, marker positions on Wm82.gnm2 and gnm4)
  data/liftover/*.paf    (scripts/liftover_align.sh)

Output
  data/curated/loci.csv   one row per record, published coordinates kept, Wm82.a4 coordinates added with
                          the method used to place them
  data/curated/placement_summary.csv
"""
import bisect
import csv
import glob
import gzip
import os
import re
import sys
from collections import Counter, defaultdict

import openpyxl

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
from lift import Liftover  # noqa: E402

XLSX = os.path.expanduser('~/Documents/projects/Soybean_QTL_Research_Database_2026-11-04.xlsx')
LI = os.path.join(ROOT, 'data', 'raw', 'legumeinfo')
OUT = os.path.join(ROOT, 'data', 'curated')
MAX_SPAN = 30_000_000  # a marker span wider than this is not used as a physical interval

CHR_LEN = {}
for line in open(os.path.join(ROOT, 'data', 'raw', 'Wm82.gnm4.4PTR.fai')):
    m = re.search(r'\.Gm(\d+)$', line.split('\t')[0])
    if m:
        CHR_LEN[f'Gm{m.group(1)}'] = int(line.split('\t')[1])


def num(v):
    if v is None:
        return None
    s = str(v).strip().replace(',', '')
    if s in ('', 'None', 'NA', 'nan'):
        return None
    try:
        return float(s)
    except ValueError:
        return None


def gm(c):
    """Normalise a chromosome label (Gm01, Chr01, 1, glyma.Wm82.gnm4.Gm01) to Gm01."""
    if c is None:
        return None
    m = re.search(r'(\d+)\s*$', str(c))
    if not m:
        return None
    n = int(m.group(1))
    return f'Gm{n:02d}' if 1 <= n <= 20 else None


# ---------------------------------------------------------------------------------------------------
# Marker positions on Wm82.a4: every gnm4 marker set directly, then gnm2-only sets lifted
# ---------------------------------------------------------------------------------------------------
def read_gff_markers(path):
    for line in gzip.open(path, 'rt'):
        if line.startswith('#'):
            continue
        f = line.rstrip('\n').split('\t')
        if len(f) < 9:
            continue
        c = gm(re.search(r'(Gm\d+)$', f[0]).group(1)) if re.search(r'Gm\d+$', f[0]) else None
        if not c:
            continue
        attrs = dict(kv.split('=', 1) for kv in f[8].split(';') if '=' in kv)
        names = [attrs.get('Name')] + attrs.get('alias', '').split(',')
        yield [n for n in names if n], c, int(f[3])


print('marker index ...')
a2lift = Liftover('Wm82a2_to_a4')
# Wm82.a1 (Glyma1.0) -> a4; built by scripts/liftover_align.sh. None until that alignment exists.
try:
    a1lift = Liftover('Wm82a1_to_a4')
    if not getattr(a1lift, 'blocks', None):
        a1lift = None
except Exception:
    a1lift = None
MRK = {}          # name (lower) -> (chr, pos, how)
for path in sorted(glob.glob(os.path.join(LI, 'markers', 'Wm82.gnm4.*', '*.gff3.gz'))):
    for names, c, p in read_gff_markers(path):
        for n in names:
            MRK.setdefault(n.lower(), (c, p, 'gnm4'))
n_direct = len(MRK)
for path in sorted(glob.glob(os.path.join(LI, 'markers', 'Wm82.gnm2.*', '*.gff3.gz'))):
    for names, c, p in read_gff_markers(path):
        if any(n.lower() in MRK for n in names):
            continue
        q = a2lift.lift(c, p)
        if q is None:
            continue
        for n in names:
            MRK.setdefault(n.lower(), (c, q, 'gnm2 lifted'))
print(f'  {n_direct:,} marker names placed directly on a4, {len(MRK) - n_direct:,} more lifted from a2')


def marker_pos(name):
    if not name:
        return None
    k = name.strip().lower()
    return MRK.get(k) or MRK.get(k.replace('satt', 'Satt'.lower()))


# ---------------------------------------------------------------------------------------------------
# Genetic maps: linkage group -> chromosome, and cM -> a4 bp by interpolation between anchored markers
# ---------------------------------------------------------------------------------------------------
LG_CHR = {}       # (map, lg) -> Gm
MAP_ANCHORS = {}  # (map, lg) -> (cM list, bp list) monotonic
STD_LG = {'A1': 5, 'A2': 8, 'B1': 11, 'B2': 14, 'C1': 4, 'C2': 6, 'D1A': 1, 'D1B': 2, 'D2': 17, 'E': 15,
          'F': 13, 'G': 18, 'H': 12, 'I': 20, 'J': 16, 'K': 9, 'L': 19, 'M': 7, 'N': 3, 'O': 10}


def lis_monotone(pts):
    """Longest increasing subsequence of bp over points sorted by cM (drops misplaced anchors)."""
    pts = sorted(pts)
    tails, idx, prev = [], [], [-1] * len(pts)
    for i, (_, b) in enumerate(pts):
        j = bisect.bisect_left(tails, b)
        if j == len(tails):
            tails.append(b); idx.append(i)
        else:
            tails[j] = b; idx[j] = i
        prev[i] = idx[j - 1] if j else -1
    out, k = [], idx[-1] if idx else -1
    while k >= 0:
        out.append(pts[k]); k = prev[k]
    return out[::-1]


for d in sorted(glob.glob(os.path.join(LI, 'maps', '*'))):
    mapname = os.path.basename(d).replace('mixed.map.', '')
    lgf = glob.glob(os.path.join(d, '*.lg.tsv.gz'))
    mkf = glob.glob(os.path.join(d, '*.mrk.tsv.gz'))
    if lgf:
        for line in gzip.open(lgf[0], 'rt'):
            if line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) >= 3 and gm(f[2]):
                LG_CHR[(mapname, f[0].replace(mapname + '_', ''))] = gm(f[2])
    pts = defaultdict(list)
    if mkf:
        for line in gzip.open(mkf[0], 'rt'):
            if line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 3 or num(f[2]) is None:
                continue
            lg = f[1].replace(mapname + '_', '')
            c = LG_CHR.get((mapname, lg))
            mp = marker_pos(f[0])
            if c and mp and mp[0] == c:
                pts[lg].append((num(f[2]), mp[1]))
    for lg, p in pts.items():
        mono = lis_monotone(p)
        if len(mono) >= 3:
            MAP_ANCHORS[(mapname, lg)] = ([a for a, _ in mono], [b for _, b in mono])


def chr_of(mapname, lg):
    c = LG_CHR.get((mapname, lg))
    if c:
        return c
    key = re.sub(r'[^A-Za-z0-9]', '', lg or '').upper()
    return f'Gm{STD_LG[key]:02d}' if key in STD_LG else None


def cm_to_bp(mapname, lg, cm):
    a = MAP_ANCHORS.get((mapname, lg))
    if not a or cm is None:
        return None
    xs, ys = a
    if cm <= xs[0]:
        i = 0
    elif cm >= xs[-1]:
        i = len(xs) - 2
    else:
        i = bisect.bisect_right(xs, cm) - 1
    x0, x1, y0, y1 = xs[i], xs[i + 1], ys[i], ys[i + 1]
    y = y0 if x1 == x0 else y0 + (cm - x0) * (y1 - y0) / (x1 - x0)
    c = chr_of(mapname, lg)
    return int(max(1, min(CHR_LEN.get(c, y), y)))


n_direct_lg = len(MAP_ANCHORS)

# Older maps (GmComposite1999, RFLP maps) have few markers with physical positions; anchor them through the
# markers they share with GmComposite2003, whose cM positions are interpolated to a4 bp.
COMP = 'GmComposite2003'
comp_pos = {}
cf = glob.glob(os.path.join(LI, 'maps', f'mixed.map.{COMP}', '*.mrk.tsv.gz'))
if cf:
    for line in gzip.open(cf[0], 'rt'):
        if not line.startswith('#'):
            f = line.rstrip('\n').split('\t')
            if len(f) >= 3 and num(f[2]) is not None:
                comp_pos[f[0]] = (f[1].replace(COMP + '_', ''), num(f[2]))
for d in sorted(glob.glob(os.path.join(LI, 'maps', '*'))):
    mapname = os.path.basename(d).replace('mixed.map.', '')
    if mapname == COMP:
        continue
    mkf = glob.glob(os.path.join(d, '*.mrk.tsv.gz'))
    if not mkf:
        continue
    pts = defaultdict(list)
    for line in gzip.open(mkf[0], 'rt'):
        if line.startswith('#'):
            continue
        f = line.rstrip('\n').split('\t')
        if len(f) < 3 or num(f[2]) is None or f[0] not in comp_pos:
            continue
        lg = f[1].replace(mapname + '_', '')
        lg2, cm2 = comp_pos[f[0]]
        c = LG_CHR.get((mapname, lg))
        if c and LG_CHR.get((COMP, lg2)) == c and (COMP, lg2) in MAP_ANCHORS:
            bp = cm_to_bp(COMP, lg2, cm2)
            if bp:
                pts[lg].append((num(f[2]), bp))
    for lg, p in pts.items():
        if (mapname, lg) in MAP_ANCHORS and len(MAP_ANCHORS[(mapname, lg)][0]) >= 10:
            continue
        mono = lis_monotone(p)
        if len(mono) >= 3:
            MAP_ANCHORS[(mapname, lg)] = ([a for a, _ in mono], [b for _, b in mono])
print(f'  {n_direct_lg} linkage groups anchored by markers with a4 positions, '
      f'{len(MAP_ANCHORS) - n_direct_lg} more through markers shared with {COMP}')


# ---------------------------------------------------------------------------------------------------
# Spreadsheet
# ---------------------------------------------------------------------------------------------------
print('spreadsheet ...')
wb = openpyxl.load_workbook(XLSX, read_only=True)


def sheet(name):
    it = wb[name].iter_rows(values_only=True)
    h = [str(x) for x in next(it)]
    return [dict(zip(h, r)) for r in it if any(v is not None for v in r)]


PUBS = {r['publication_id']: r for r in sheet('Publications')}
COLL = {r['collection_id']: r for r in sheet('SoyBase collections')}
TRAITMAP = {}
for r in sheet('Trait map'):
    if r.get('trait_original'):
        TRAITMAP[str(r['trait_original']).strip().lower()] = (r['trait_harmonized'], r['trait_category'])

CATEGORY_RULES = [
    ('Biotic resistance', r'nematode|rust|rot|blight|mosaic|virus|aphid|resist|mildew|wilt|spot|sclerotinia|phytophthora|insect|earworm|cyst|frogeye|anthracnose|canker|pod borer|stink bug|soybean looper|disease|pathogen|fusarium|pythium|charcoal'),
    ('Abiotic stress', r'drought|salt|saline|chloride|flood|waterlog|cold|chill|frost|heat|iron deficiency|chlorosis|aluminum|alkal|tolerance|wilting|submergence|ozone|stress'),
    ('Seed composition and quality', r'oil|protein|seed composition|fatty|linole|oleic|palmit|stearic|sucrose|raffinose|stachyose|isoflavon|daidz|genist|glycit|amino|lysine|methionine|cysteine|tocopherol|saponin|carbohydrate|lipoxygenase|trypsin|glycinin|conglycinin|seed coat|hilum|seed quality|phytate|mineral|seed .*content|seed .*concentration|seed lys|seed thr|seed met'),
    ('Yield and yield components', r'yield|seed weight|seed number|pod number|seeds per pod|100-seed|hundred|seed size|seed set|pods per|branch|harvest index|biomass'),
    ('Development and phenology', r'flower|maturity|reproductive|pod fill|seed fill|days to|photoperiod|juvenile|r1|r8|growth stage|senescence|germination|emergence|dormancy'),
    ('Morphology and growth', r'height|lodging|leaf|stem|node|internode|canopy|pubescence|root|shoot|plant shape|growth habit|determinacy|petiole|pod (?:shattering|dehiscence)|shatter|seedling|hypocotyl|color|colour'),
    ('Physiology and nutrition', r'photosynth|chlorophyll|nitrogen|fixation|nodul|water use|transpiration|stomat|carbon isotope|ureide|phosph|potassium|ash|uptake|leaflet area|specific leaf'),
]


def classify(trait, category_hint=None):
    t = (trait or '').strip()
    hit = TRAITMAP.get(t.lower())
    if hit and hit[1] and not str(hit[1]).startswith('Other'):
        return hit[0] or t, hit[1]
    if category_hint and not str(category_hint).startswith('Other'):
        return t, category_hint
    low = t.lower()
    for cat, rx in CATEGORY_RULES:
        if re.search(rx, low):
            return (hit[0] if hit and hit[0] else t), cat
    return (hit[0] if hit and hit[0] else t), 'Other'


def pub_fields(pid=None, doi=None):
    p = PUBS.get(pid) if pid else None
    doi = (doi or (p or {}).get('doi') or '').strip()
    year = (p or {}).get('year')
    title = (p or {}).get('title') or ''
    authors = (p or {}).get('authors') or ''
    journal = (p or {}).get('journal') or ''
    first = str(authors).split(',')[0].strip() if authors else ''
    ref = f'{first} et al. ({year}) {title}. {journal}.'.strip() if first else (title or '')
    return doi, (int(year) if num(year) else ''), ref


RECORDS = []
FIELDS = ['record_id', 'source', 'record_type', 'locus_name', 'trait', 'trait_category', 'trait_original',
          'chromosome', 'start_bp', 'end_bp', 'peak_bp', 'placement', 'placement_flag',
          'published_chromosome', 'published_start', 'published_end', 'published_peak', 'published_assembly',
          'genetic_map', 'linkage_group', 'start_cM', 'end_cM', 'peak_cM',
          'lod', 'p_value', 'pve', 'additive_effect', 'markers', 'population', 'population_size',
          'environment', 'method', 'doi', 'year', 'reference', 'collection', 'source_url',
          'evidence_locator', 'also_in', 'note', 'candidate_gene']


def add(**kw):
    r = {k: '' for k in FIELDS}
    r.update({k: ('' if v is None else v) for k, v in kw.items()})
    RECORDS.append(r)
    return r


# ---------------------------------------------------------------------------------------------------
# 1. SoyBase QTL collections
# ---------------------------------------------------------------------------------------------------
print('SoyBase QTL ...')
sb_qtl_index = {}
for d in sorted(glob.glob(os.path.join(LI, 'qtl', '*'))):
    coll = os.path.basename(d)
    meta = COLL.get(coll, {})
    doi = (meta.get('doi_original') or '').strip()
    yr = re.search(r'_(\d{4})[a-z]?$', coll)
    year = int(yr.group(1)) if yr else ''
    title = meta.get('crossref_title') or meta.get('title_original') or ''
    auth = coll.split('.qtl.')[-1]
    authors = re.sub(r'_\d{4}[a-z]?$', '', auth).replace('_', ', ')
    ref = f'{authors.split(",")[0]} et al. ({year}) {title}.' if title else f'{authors} ({year})'
    mk = defaultdict(list)
    for f in glob.glob(os.path.join(d, '*.qtlmrk.tsv.gz')):
        for line in gzip.open(f, 'rt'):
            if line.startswith('#'):
                continue
            x = line.rstrip('\n').split('\t')
            if len(x) >= 4:
                mk[x[0]].append(x[3])
    for f in glob.glob(os.path.join(d, '*.qtl.tsv.gz')):
        for line in gzip.open(f, 'rt'):
            if line.startswith('#'):
                continue
            x = line.rstrip('\n').split('\t') + [''] * 13
            qid, trait, gmap, lg = x[0], x[1], x[2], x[3]
            s_cm, e_cm, p_cm = num(x[4]), num(x[5]), num(x[6])
            lod, r2 = num(x[8]), num(x[11]) if num(x[11]) is not None else num(x[10])
            c = chr_of(gmap, lg)
            markers = mk.get(qid, [])
            placed = [marker_pos(m) for m in markers]
            placed = [p for p in placed if p and p[0] == c]
            start = end = peak = None
            how = ''
            if placed:
                ps = sorted(p[1] for p in placed)
                if ps[-1] - ps[0] <= MAX_SPAN:
                    start, end, how = ps[0], ps[-1], f'markers on a4 ({len(ps)} of {len(markers)})'
            if start is None and c:
                a, b = cm_to_bp(gmap, lg, s_cm), cm_to_bp(gmap, lg, e_cm)
                if a and b:
                    start, end, how = min(a, b), max(a, b), f'cM interpolation on {gmap}'
            if p_cm is not None and c:
                pk = cm_to_bp(gmap, lg, p_cm)
                if pk and start and start <= pk <= end:
                    peak = pk
            tr, cat = classify(trait)
            r = add(source='SoyBase', record_type='QTL', locus_name=qid, trait=tr, trait_category=cat,
                    trait_original=trait, chromosome=c, start_bp=start, end_bp=end, peak_bp=peak,
                    placement=how or 'not placed', genetic_map=gmap, linkage_group=lg, start_cM=s_cm,
                    end_cM=e_cm, peak_cM=p_cm, lod=lod, pve=r2, markers=';'.join(markers),
                    population=meta.get('population') or coll.split('.qtl.')[0].replace('_x_', ' x '),
                    doi=doi, year=year, reference=ref, collection=coll,
                    source_url=f'https://data.legumeinfo.org/Glycine/max/qtl/{coll}/')
            sb_qtl_index.setdefault((qid.strip().lower(), tr.strip().lower()), r)
            sb_qtl_index.setdefault((qid.strip().lower(), ''), r)

# ---------------------------------------------------------------------------------------------------
# 2. SoyBase GWAS collections
# ---------------------------------------------------------------------------------------------------
print('SoyBase GWAS ...')
for d in sorted(glob.glob(os.path.join(LI, 'gwas', '*'))):
    coll = os.path.basename(d)
    meta = COLL.get(coll, {})
    doi = (meta.get('doi_original') or '').strip()
    yr = re.search(r'_(\d{4})[a-z]?$', coll)
    year = int(yr.group(1)) if yr else ''
    title = meta.get('crossref_title') or meta.get('title_original') or ''
    first = coll.split('.gwas.')[-1].split('_')[0]
    for f in glob.glob(os.path.join(d, '*.result.tsv.gz')):
        for line in gzip.open(f, 'rt'):
            if line.startswith('#'):
                continue
            x = line.rstrip('\n').split('\t')
            if len(x) < 3:
                continue
            trait, marker, pv = x[0], x[1], num(x[2])
            mp = marker_pos(marker)
            tr, cat = classify(trait)
            add(source='SoyBase', record_type='GWAS', locus_name=marker, trait=tr, trait_category=cat,
                trait_original=trait, chromosome=mp[0] if mp else '', start_bp=mp[1] if mp else '',
                end_bp=mp[1] if mp else '', peak_bp=mp[1] if mp else '',
                placement=f'marker on a4 ({mp[2]})' if mp else 'marker not placed', p_value=pv,
                markers=marker, method='GWAS', doi=doi, year=year,
                reference=f'{first} et al. ({year}) {title}.', collection=coll,
                source_url=f'https://data.legumeinfo.org/Glycine/max/gwas/{coll}/')

# ---------------------------------------------------------------------------------------------------
# 3. SoyOmics QTL (ZH13 gnm2) and GWAS; merged into SoyBase records when the same QTL
# ---------------------------------------------------------------------------------------------------
print('SoyOmics ...')
zh = Liftover('ZH13v2_to_a4')
n_merged = 0
for sh, rtype in (('QTL database', 'QTL'), ('GWAS database', 'GWAS')):
    for x in sheet(sh):
        c0 = gm(x.get('chromosome'))
        s0, e0, p0 = num(x.get('start_bp')), num(x.get('end_bp')), num(x.get('peak_bp'))
        if rtype == 'GWAS' and s0 is None:
            s0 = e0 = p0
        a = b = flag = None
        if c0 and s0 is not None:
            a, b, flag = zh.lift_interval(c0, int(s0), int(e0) if e0 is not None else int(s0))
        pk = zh.lift(c0, int(p0)) if (c0 and p0 is not None) else None
        tr, cat = classify(x.get('trait_harmonized') or x.get('trait_original'), x.get('trait_category'))
        name = str(x.get('locus_name') or '').strip()
        if rtype == 'QTL':
            hit = sb_qtl_index.get((name.lower(), tr.lower())) or sb_qtl_index.get((name.lower(), ''))
            if hit:
                n_merged += 1
                hit['also_in'] = 'SoyOmics'
                hit['published_chromosome'] = hit['published_chromosome'] or c0
                hit['published_start'] = hit['published_start'] or s0
                hit['published_end'] = hit['published_end'] or e0
                hit['published_assembly'] = hit['published_assembly'] or 'ZH13 gnm2 (SoyOmics)'
                if (not hit['start_bp'] or hit['placement'].startswith('cM')) and a:
                    hit.update(chromosome=c0, start_bp=a, end_bp=b, placement='SoyOmics interval lifted ZH13 gnm2 -> a4',
                               placement_flag=flag or '')
                continue
        doi, year, ref = pub_fields(x.get('publication_id'), x.get('doi'))
        if not doi and (not ref or ref.strip() in ('()', '')):
            # SoyOmics gives no original study for this record: cite the compilation itself
            year = year or 2023
            ref = 'SoyOmics compilation; original study not given (Liu Y et al. 2023, SoyOmics: a deeply integrated database on soybean multi-omics. Mol Plant 16:794-797, doi:10.1016/j.molp.2023.03.011)'
        add(source='SoyOmics', record_type=rtype, locus_name=name, trait=tr, trait_category=cat,
            trait_original=x.get('trait_original'), chromosome=c0 if a else '', start_bp=a, end_bp=b,
            peak_bp=pk, placement='lifted ZH13 gnm2 -> a4' if a else 'not placed', placement_flag=flag or '',
            published_chromosome=c0, published_start=s0, published_end=e0, published_peak=p0,
            published_assembly='ZH13 gnm2 (SoyOmics)', lod=num(x.get('lod')), p_value=num(x.get('p_value')),
            pve=num(x.get('pve_percent')), markers=x.get('locus_name') if rtype == 'GWAS' else '',
            method='GWAS' if rtype == 'GWAS' else (x.get('method') or ''), doi=doi, year=year, reference=ref,
            source_url=x.get('source_url'), evidence_locator=x.get('evidence_locator'), note=x.get('notes'))
print(f'  {n_merged:,} SoyOmics QTL matched a SoyBase QTL and were merged into it')

# ---------------------------------------------------------------------------------------------------
# 4. Primary literature (Wm82.a2) and 5. published meta-QTL (cM)
# ---------------------------------------------------------------------------------------------------
print('literature + meta-QTL ...')
CONS = defaultdict(list)  # Consensus 4.0 cM -> a4 bp from the consensus40 marker set
for path in glob.glob(os.path.join(LI, 'markers', 'Wm82.gnm4.mrk.consensus40', '*.gff3.gz')):
    for line in gzip.open(path, 'rt'):
        m = re.search(r'genetic_location=Gm(\d+):([\d.]+)cM', line)
        if m and not line.startswith('#'):
            f = line.split('\t')
            CONS[f'Gm{int(m.group(1)):02d}'].append((float(m.group(2)), int(f[3])))
for c in CONS:
    mono = lis_monotone(CONS[c])
    CONS[c] = ([a for a, _ in mono], [b for _, b in mono])


def cons_bp(c, cm):
    if c not in CONS or cm is None:
        return None
    xs, ys = CONS[c]
    i = min(max(bisect.bisect_right(xs, cm) - 1, 0), len(xs) - 2)
    x0, x1, y0, y1 = xs[i], xs[i + 1], ys[i], ys[i + 1]
    y = y0 if x1 == x0 else y0 + (cm - x0) * (y1 - y0) / (x1 - x0)
    return int(max(1, min(CHR_LEN.get(c, y), y)))


for sh in ('Literature loci', 'Published meta-QTL'):
    for x in sheet(sh):
        c0 = gm(x.get('chromosome'))
        s0, e0, p0 = num(x.get('start_bp')), num(x.get('end_bp')), num(x.get('peak_bp'))
        asm = str(x.get('reference_genome') or '')
        a = b = pk = None
        how, flag = 'not placed', ''
        if c0 and s0 is not None and 'a2' in asm:
            a, b, flag = a2lift.lift_interval(c0, int(s0), int(e0 if e0 is not None else s0))
            how = 'lifted Wm82.a2 -> a4' if a else how
        elif c0 and s0 is not None and ('a4' in asm or 'gnm4' in asm):
            a, b, how = int(s0), int(e0 if e0 is not None else s0), 'published on a4'
        elif c0 and num(x.get('start_cM')) is not None and sh == 'Published meta-QTL':
            u, v = cons_bp(c0, num(x.get('start_cM'))), cons_bp(c0, num(x.get('end_cM')))
            if u and v:
                a, b = min(u, v), max(u, v)
                how, flag = 'approximate: cM on Consensus 4.0 -> a4', 'meta-QTL map assumed to match Consensus 4.0'
        if c0 and p0 is not None and 'a2' in asm:
            pk = a2lift.lift(c0, int(p0))
        tr, cat = classify(x.get('trait_harmonized') or x.get('trait_original'), x.get('trait_category'))
        doi, year, ref = pub_fields(x.get('publication_id'), x.get('doi'))
        add(source='Literature' if sh == 'Literature loci' else 'Published meta-QTL',
            record_type='meta-QTL' if sh == 'Published meta-QTL' else (x.get('record_type') or 'QTL'),
            locus_name=x.get('locus_name'), trait=tr, trait_category=cat, trait_original=x.get('trait_original'),
            chromosome=c0 if a else '', start_bp=a, end_bp=b, peak_bp=pk, placement=how, placement_flag=flag or '',
            published_chromosome=c0, published_start=s0, published_end=e0, published_peak=p0,
            published_assembly=asm, start_cM=num(x.get('start_cM')), end_cM=num(x.get('end_cM')),
            peak_cM=num(x.get('peak_cM')), lod=num(x.get('lod')), p_value=num(x.get('p_value')),
            pve=num(x.get('pve_percent')), additive_effect=num(x.get('additive_effect')),
            markers=';'.join(m for m in (x.get('marker_left'), x.get('marker_right')) if m),
            population=x.get('population'), population_size=x.get('population_size'),
            environment=x.get('environment'), method=x.get('method'), doi=doi, year=year, reference=ref,
            source_url=x.get('source_url'), evidence_locator=x.get('evidence_locator'), note=x.get('notes'))

# ---------------------------------------------------------------------------------------------------
# 6. Published meta-QTL papers (curate_metaqtl.py): their meta-QTL, and the input QTL they publish for
#    source studies that have no records here yet (so nothing is counted twice)
# ---------------------------------------------------------------------------------------------------
CUR = os.path.join(ROOT, 'data', 'curated')


def place_markers(c0, left, right, a2l=None, a2r=None, cm=(None, None)):
    """a4 interval from flanking markers; else lifted Wm82.a2 bp; else cM on Consensus 4.0."""
    pts = [marker_pos(m) for m in (left, right) if m]
    pts = [q for q in pts if q and q[0] == c0]
    if pts:
        xs = [q[1] for q in pts]
        return min(xs), max(xs), 'flanking markers on a4', '' if len(pts) == 2 else 'one flanking marker placed'
    bp = [v for v in (a2l, a2r) if v not in (None, '')]
    if bp:
        a, b, flag = a2lift.lift_interval(c0, int(float(min(bp, key=float))), int(float(max(bp, key=float))))
        if a:
            return a, b, 'lifted Wm82.a2 -> a4', flag or ''
    u, v = (cons_bp(c0, cm[0]) if cm[0] not in (None, '') else None), (cons_bp(c0, cm[1]) if cm[1] not in (None, '') else None)
    if u and v:
        return min(u, v), max(u, v), 'approximate: cM on Consensus 4.0 -> a4', ''
    return None, None, 'not placed', ''


if os.path.exists(os.path.join(CUR, 'metaqtl_literature.csv')):
    print('meta-QTL papers ...')
    done = {(r['doi'].lower(), r['locus_name']) for r in RECORDS if r['record_type'] == 'meta-QTL'}
    n0 = len(RECORDS)
    for x in csv.DictReader(open(os.path.join(CUR, 'metaqtl_literature.csv'))):
        doi = 'https://doi.org/' + x['paper_doi']
        if (doi.lower(), x['locus_name']) in done:
            continue
        c0 = gm(x['chromosome'])
        a, b, how, flag = place_markers(c0, x.get('marker_left'), x.get('marker_right'), x.get('left_bp'), x.get('right_bp'),
                                        (num(x.get('start_cM')), num(x.get('end_cM'))))
        tr, cat = classify(x['trait'])
        add(source='Published meta-QTL', record_type='meta-QTL', locus_name=x['locus_name'], trait=tr, trait_category=cat,
            trait_original=x['trait'], chromosome=c0 if a else '', start_bp=a, end_bp=b, placement=how, placement_flag=flag,
            published_chromosome=c0, published_start=num(x.get('left_bp')), published_end=num(x.get('right_bp')),
            published_assembly=x.get('assembly') if x.get('left_bp') else '', genetic_map=x.get('map'),
            start_cM=num(x.get('start_cM')), end_cM=num(x.get('end_cM')), peak_cM=num(x.get('peak_cM')), pve=num(x.get('pve')),
            markers=';'.join(m for m in (x.get('marker_left'), x.get('marker_right')) if m), doi=doi, year=int(x['year']),
            reference=x['reference'], method='QTL meta-analysis (BioMercator)', candidate_gene=x.get('candidate_genes', ''),
            evidence_locator=x['paper_pmcid'], note=';'.join(v for v in (f"{x['n_qtl']} input QTL" if x.get('n_qtl') else '', x.get('note', '')) if v))
    print(f'  {len(RECORDS) - n0:,} meta-QTL added')

    src = list(csv.DictReader(open(os.path.join(CUR, 'metaqtl_source_studies.csv'))))
    have_doi = {r['doi'].lower().replace('https://doi.org/', '') for r in RECORDS if r['doi']}

    sds = [z for z in src if z['paper_doi'] == '10.3390/plants15172691']
    sds_by_id = {}
    import openpyxl as _ox
    _s1 = os.path.join(ROOT, 'data/literature/metaqtl/data/literature/papers/PMC13567664/supp_x/Table S1.xlsx')
    if os.path.exists(_s1):
        for row in _ox.load_workbook(_s1, read_only=True).worksheets[0].iter_rows(values_only=True):
            if row and row[0] is not None and str(row[0]).isdigit():
                hit = [z for z in sds if z['study'] == f'{row[1]} {row[2]}']
                if hit:
                    sds_by_id[str(row[0])] = hit[0]
    lod = [z for z in src if z['paper_doi'] == '10.1038/s41598-019-42965-6']
    n0, skipped = len(RECORDS), Counter()
    for x in csv.DictReader(open(os.path.join(CUR, 'metaqtl_input_qtl.csv'))):
        if x['study_key'].startswith('SDS-'):
            st = sds_by_id.get(x['study_key'][4:])
        else:
            au, yr = x['study_authors'].split()[0], x['study_year']
            st = next((z for z in lod if z['citation'].startswith(au) and yr in z['citation']), None)
        sdoi = (st or {}).get('doi', '')
        if sdoi and sdoi.lower() in have_doi:
            skipped['study already has records'] += 1; continue
        c0 = gm(x['chromosome'])
        a, b, how, flag = place_markers(c0, x.get('marker_left') if not x.get('start_bp') else '', x.get('marker_right') if not x.get('start_bp') else '',
                                        x.get('start_bp'), x.get('end_bp'), (num(x.get('start_cM')), num(x.get('end_cM'))))
        if not a and x.get('marker_peak'):
            q = marker_pos(x['marker_peak'])
            if q and q[0] == c0:
                a = b = q[1]; how = 'peak marker on a4'
        tr, cat = classify(x['trait'])
        add(source='Meta-QTL paper input', record_type='QTL', locus_name=x['locus_name'], trait=tr, trait_category=cat,
            trait_original=x['trait'], chromosome=c0 if a else '', start_bp=a, end_bp=b, placement=how, placement_flag=flag,
            published_chromosome=c0, published_start=num(x.get('start_bp')), published_end=num(x.get('end_bp')),
            published_assembly=x.get('assembly'), peak_cM=num(x.get('peak_cM')), lod=num(x.get('lod')), pve=num(x.get('pve')),
            markers=';'.join(m for m in (x.get('marker_left'), x.get('marker_peak'), x.get('marker_right')) if m),
            doi=('https://doi.org/' + sdoi) if sdoi else '', year=num(x.get('study_year')) and int(num(x['study_year'])),
            reference=f"{x['study_authors']} ({x['study_year']}) {x.get('study_title') or ''}".strip(),
            evidence_locator=x['location'], note='as compiled in ' + x['source_paper_doi'] + ('' if sdoi else '; source study DOI not resolved'))
    print(f'  {len(RECORDS) - n0:,} input QTL added from meta-QTL papers; skipped: {dict(skipped)}')

# ---------------------------------------------------------------------------------------------------
# 7. Machine-extracted literature loci (extract_tables.py -> filter_literature_auto.py): placed, soybean-titled only
# ---------------------------------------------------------------------------------------------------
_m = os.path.join(CUR, 'literature_auto_merge.csv')
if os.path.exists(_m):
    have_doi = {r['doi'].lower() for r in RECORDS if r['doi']}
    n0 = len(RECORDS)
    for x in csv.DictReader(open(_m)):
        if x['doi'].lower() in have_doi:
            continue
        tr, cat = classify(x['trait_original'] or x['trait'], x.get('trait_category'))
        x.update(trait=tr, trait_category=cat, source='Literature (auto)', placement_flag='machine-extracted')
        add(**{k: x.get(k, '') for k in FIELDS if k != 'record_id'})
    print(f'  {len(RECORDS) - n0:,} machine-extracted literature loci added')

# ---------------------------------------------------------------------------------------------------
# 9. SSBP meta-GWAS atlas (Liu et al. 2026 Mol Plant): lead SNPs and QTL regions, Wm82_NJAU -> a4 (build_ssbp.py)
# ---------------------------------------------------------------------------------------------------
_s = os.path.join(CUR, 'ssbp_loci.csv')
if os.path.exists(_s):
    n0 = len(RECORDS)
    for x in csv.DictReader(open(_s)):
        tr, cat = classify(x['trait_full'], None)
        placed = bool(x['start_bp'])
        add(source='SSBP', record_type='GWAS', locus_name=x['lead_snp'].replace('rs:', 'Gm'), trait=tr, trait_category=cat,
            trait_original=f"{x['trait_full']} ({x['trait_code']})", chromosome=x['chromosome'] if placed else '',
            start_bp=x['start_bp'], end_bp=x['end_bp'], peak_bp=x['peak_bp'],
            placement='gene-anchor interpolation Wm82_NJAU -> a4' if placed else 'not placed',
            published_chromosome=x['chromosome'], published_start=x['njau_start'], published_end=x['njau_end'],
            published_peak=x['njau_peak'], published_assembly='Wm82_NJAU gnm1', p_value=num(x['p']),
            additive_effect=num(x['beta']), population='USDA Soybean Germplasm Collection',
            population_size=x.get('accessions', ''), method=f"{x['strategy']} (SSBP)",
            doi='https://doi.org/10.1016/j.molp.2026.04.001', year=2026,
            reference='Liu J et al. (2026) SSBP: a soybean smart breeding platform integrating with a meta-GWAS-based pleiotropy-aware QTL atlas. Mol Plant',
            source_url='https://biotec2.njau.edu.cn/ssbp/traitQtl.php',
            note=';'.join(v for v in (f"allele freq {x['freq']}" if x['freq'] else '', f"pleiotropic with {x['pleiotropy']}" if x['pleiotropy'] else '') if v))
    print(f'  {len(RECORDS) - n0:,} SSBP meta-GWAS loci added')

# ---------------------------------------------------------------------------------------------------
# 8. Confidence interval for peak-only QTL from population size and R2 (as in the Sorghum QTL Atlas):
#    F2 / backcross: CI = 530 / (N R2) cM (Darvasi & Soller 1997); RIL: CI = 163 / (N R2) cM (Guo et al. 2006);
#    converted to bp with the local cM -> bp slope of Consensus 4.0 around the peak.
# ---------------------------------------------------------------------------------------------------
def pop_type(*texts):
    t = ' '.join(str(x or '') for x in texts).lower()
    if re.search(r'\bf2\b|f2:3|\bbc\d|backcross', t):
        return 'F2', 530.0
    if re.search(r'\bril|recombinant inbred|f[5-9]\b|f[5-9]:|f1[0-9]\b', t):
        return 'RIL', 163.0
    return None, None


def bp_per_cM(c, pos):
    if c not in CONS:
        return None
    xs, ys = CONS[c]
    i = min(max(bisect.bisect_right(ys, pos) - 1, 0), len(ys) - 2)
    lo, hi = max(0, i - 3), min(len(ys) - 1, i + 4)
    dx, dy = xs[hi] - xs[lo], ys[hi] - ys[lo]
    return dy / dx if dx > 0 and dy > 0 else None


n_ci = 0
for r in RECORDS:
    if r['record_type'] != 'QTL' or not r['start_bp'] or r['start_bp'] != r['end_bp']:
        continue
    pve, N = num(r.get('pve')), num(r.get('population_size'))
    kind, k = pop_type(r.get('population'), r.get('method'), r.get('note'))
    slope = bp_per_cM(r['chromosome'], int(r['start_bp']))
    if not (pve and N and k and slope) or pve <= 0:
        continue
    r2 = pve / 100 if pve > 1 else pve
    ci = min(k / (N * r2), 30.0)
    half = int(ci / 2 * slope)
    pk = int(r['start_bp'])
    r['peak_bp'] = r['peak_bp'] or pk
    r['start_bp'], r['end_bp'] = max(1, pk - half), min(CHR_LEN.get(r['chromosome'], pk + half), pk + half)
    r['placement_flag'] = ((r['placement_flag'] + '; ') if r['placement_flag'] else '') + f'CI {ci:.1f} cM from N={int(N)} and R2 ({kind} formula)'
    n_ci += 1
print(f'  {n_ci:,} peak-only QTL given a CI from N and R2')

# ---------------------------------------------------------------------------------------------------
os.makedirs(OUT, exist_ok=True)
prefix = {'QTL': 'SQ', 'GWAS': 'SG', 'meta-QTL': 'SM'}
cnt = Counter()
for r in RECORDS:
    p = prefix.get(r['record_type'], 'SQ')
    cnt[p] += 1
    r['record_id'] = f'{p}{cnt[p]:05d}'
with open(os.path.join(OUT, 'loci.csv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=FIELDS)
    w.writeheader()
    w.writerows(RECORDS)
summ = Counter((r['source'], r['record_type'], r['placement'].split(' (')[0]) for r in RECORDS)
with open(os.path.join(OUT, 'placement_summary.csv'), 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['source', 'record_type', 'placement', 'n'])
    for k, v in sorted(summ.items()):
        w.writerow([*k, v])
print(f'{len(RECORDS):,} records written')
for k, v in sorted(summ.items()):
    print(f'  {v:>7,}  {k[0]:<20} {k[1]:<9} {k[2]}')
