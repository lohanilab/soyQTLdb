"""Curate published soybean meta-QTL papers: their meta-QTL, the input QTL they publish, and the studies they combined.

Reads the fetched open-access papers in data/literature/metaqtl/data/literature/papers/<PMCID>/ (JATS tables,
supplements unpacked to supp_x/) and writes, in data/curated/:
  metaqtl_literature.csv      one row per meta-QTL (markers, cM on Consensus 4.0, Wm82.a2 bp when published)
  metaqtl_input_qtl.csv       input QTL published by the meta-QTL papers (SDS Table S2, Hwang & Lee Table S2)
  metaqtl_source_studies.csv  every study each meta-QTL paper combined, resolved to a DOI via Crossref,
                              with whether it already contributes records to SoybeanQTLdb
Positions are kept as published; build_records.py places them on Wm82.a4.
"""
import csv, json, os, re, sys, time, urllib.parse, urllib.request, difflib, glob
import openpyxl

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
P = os.path.join(ROOT, 'data/literature/metaqtl/data/literature/papers')
OUT = os.path.join(ROOT, 'data/curated')
CACHE = os.path.join(ROOT, 'data/literature/crossref_cache.json')
UA = 'SoybeanQTLdb-curation/1.0 (academic database)'
cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}

PAPERS = {
    'PMC5486003': dict(doi='10.3390/ijms18061180', ref='Van K, McHale LK (2017) Meta-analyses of QTLs associated with protein and oil contents and compositions in soybean seed. Int J Mol Sci', year=2017),
    'PMC9818467': dict(doi='10.3390/cells12010097', ref='Kumar V et al. (2022) Pinpointing genomic regions and candidate genes associated with seed oil and protein content in soybean through an integrative transcriptomic and QTL meta-analysis. Cells', year=2022),
    'PMC6484036': dict(doi='10.1038/s41598-019-42965-6', ref='Hwang S, Lee TG (2019) Integration of lodging resistance QTL in soybean. Sci Rep', year=2019),
    'PMC13567664': dict(doi='10.3390/plants15172691', ref='Kantartzi SK (2026) Meta-QTL analysis reveals consensus genomic regions and candidate genes for resistance to sudden death syndrome in soybean. Plants', year=2026),
}


def tsv(pmc, n):
    return list(csv.reader(open(f'{P}/{pmc}/tables/table_{n:02d}.tsv'), delimiter='\t'))


def num(s):
    s = str(s or '').replace(',', '').replace('\u2009', '').strip()
    m = re.match(r'^-?\d+(\.\d+)?$', s)
    return float(s) if m else None


def rng(s):
    m = re.match(r'\s*([\d.]+)\s*[–\-]\s*([\d.]+)', str(s or ''))
    return (float(m.group(1)), float(m.group(2))) if m else (None, None)


def xl(path, sheet=0):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb.worksheets[sheet] if isinstance(sheet, int) else wb[sheet]
    return [list(r) for r in ws.iter_rows(values_only=True)]


MQ = []


def mq(pmc, **kw):
    r = dict(paper_pmcid=pmc, paper_doi=PAPERS[pmc]['doi'], reference=PAPERS[pmc]['ref'], year=PAPERS[pmc]['year'],
             map='Soybean Consensus 4.0', assembly='Wm82.a2', candidate_genes='', n_qtl='', note='')
    r.update(kw)
    MQ.append(r)


# --- Van & McHale 2017: main Table 1 (34 meta-QTL; trait groups as header rows) + candidate genes Table 2
TR_VAN = {'Protein+Oil': 'Seed protein and oil', 'Protein': 'Seed protein content', 'Oil': 'Seed oil content',
          'Protein+Cys+Met': 'Seed protein and sulfur amino acids'}
cands = {}
cur = None
for r in tsv('PMC5486003', 2)[1:]:
    if r[1].strip():
        cur = r[1].strip()
    if len(r) > 2 and re.match(r'Glyma\.', r[2] or '', re.I):
        cands.setdefault(cur, []).append(r[2].replace('g', 'G', 1) if False else re.sub(r'(?i)glyma\.(\d\d)g', lambda m: f'Glyma.{m.group(1)}G', r[2].strip()))
chrom, trait = None, None
for r in tsv('PMC5486003', 1)[2:]:
    r += [''] * (16 - len(r))
    m = re.match(r'(\d+)', r[0])
    if m and r[1] == r[2] and r[1]:
        chrom, trait = int(m.group(1)), r[1]; continue
    if not m and r[1] and r[1] == r[2]:
        trait = r[1]; continue
    if not re.match(r'm[A-Z]+\d+-\d+', r[1]):
        continue
    lo, hi = rng(r[3])
    mq('PMC5486003', locus_name=r[1], trait=TR_VAN.get(trait, trait), chromosome=chrom, peak_cM=num(r[2]), start_cM=lo, end_cM=hi,
       n_qtl=r[5], marker_left=r[7], left_bp=num(r[9].replace(',', '').replace('6,712097', '6712097')) or num(re.sub(r'\D', '', r[9])),
       marker_right=r[11], right_bp=num(re.sub(r'\D', '', r[13])), candidate_genes=';'.join(cands.get(r[1], [])[:20]))

# --- Kumar et al. 2022: Table S3 (all meta-QTL, markers with Wm82.a2 positions) + selected candidate genes (Table S9)
ksel = {}
for row in xl(glob.glob(f'{P}/PMC9818467/supp_x/Table S 9 new.xlsx')[0], 'annotation of selected genes')[2:]:
    if row[0] and str(row[0]).startswith('Glyma') and row[3]:
        ksel.setdefault(str(row[3]).strip(), []).append(str(row[0]).strip())
for row in xl(glob.glob(f'{P}/PMC9818467/supp_x/Table S 3.xlsx')[0])[2:]:
    if not row or not row[0] or not str(row[0]).startswith('METAQTL'):
        continue
    name = str(row[0]).strip()
    m = re.match(r'METAQTL-(OC|PC)_(\d+)\.', name)
    a, b = num(row[2]), num(row[5])
    mq('PMC9818467', locus_name=name, trait='Seed oil content' if m.group(1) == 'OC' else 'Seed protein content', chromosome=int(m.group(2)),
       peak_cM=num(row[7]), start_cM=min(a, b) if a is not None and b is not None else a, end_cM=max(a, b) if a is not None and b is not None else b,
       n_qtl=row[8] or '', marker_left=row[1], left_bp=num(row[3]), marker_right=row[4], right_bp=num(row[6]),
       candidate_genes=';'.join(ksel.get(name, [])[:20]))

# --- Hwang & Lee 2019: Table 5 (lodging meta-QTL; flanking markers with Consensus 4.0 cM)
for r in tsv('PMC6484036', 5)[3:]:
    r += [''] * (9 - len(r))
    if not re.match(r'mqloding', r[1]):
        continue
    l, rr = num(r[6]), num(r[8])
    mq('PMC6484036', locus_name=r[1], trait='Lodging', chromosome=int(r[0]), peak_cM=num(r[3]), start_cM=l, end_cM=rr,
       n_qtl=r[2], marker_left=r[5], marker_right=r[7], left_bp=None, right_bp=None, pve=num(r[4]) * 100 if num(r[4]) is not None else None,
       note='flanking-marker cM positions on Consensus 4.0')

# --- Kantartzi 2026 (SDS): Table 2 (MQTL, consensus CI cM) + Table 3 candidate genes
sc = {}
for r in tsv('PMC13567664', 3)[1:]:
    if len(r) > 2 and r[2].startswith('Glyma'):
        sc.setdefault(r[1].strip(), []).append(r[2].strip())
for r in tsv('PMC13567664', 2)[1:]:
    if not r or not r[0].startswith('MQTL'):
        continue
    lo, hi = rng(r[2])
    mq('PMC13567664', locus_name=r[0], trait='Sudden death syndrome resistance', chromosome=int(r[1]), peak_cM=num(r[3]), start_cM=lo, end_cM=hi,
       n_qtl=r[4], marker_left='', marker_right='', left_bp=None, right_bp=None, pve=num(r[6]), candidate_genes=';'.join(sc.get(r[0], [])),
       note=f'{r[5]} supporting studies')

# ---------------------------------------------------------------------------------------------------
# Input QTL published by the meta-QTL papers
INQ = []
s1 = {str(r[0]): r for r in xl(f'{P}/PMC13567664/supp_x/Table S1.xlsx')[2:] if r and r[0] is not None}
for r in xl(f'{P}/PMC13567664/supp_x/Table S2.xlsx')[2:]:
    if not r or r[0] is None or not r[1]:
        continue
    st = s1.get(str(r[0]))
    pos = [int(m.group(1)) for x in (r[4], r[5]) for m in [re.match(r'Gm\d+_(\d+)', str(x or ''))] if m]
    INQ.append(dict(source_paper_doi=PAPERS['PMC13567664']['doi'], study_key=f'SDS-{r[0]}', study_authors=st[1] if st else '',
                    study_year=st[2] if st else '', study_title=st[3] if st else '', trait='Sudden death syndrome resistance',
                    locus_name=r[1], chromosome=r[2], marker_left=r[4] or '', marker_right=r[5] or '',
                    start_bp=min(pos) if pos else '', end_bp=max(pos) if pos else '', assembly='Wm82.a2' if pos else '',
                    peak_cM=r[3] if r[3] is not None else '', start_cM=r[6] if r[6] is not None else '', end_cM=r[7] if r[7] is not None else '',
                    lod=r[8] if r[8] is not None else '', pve=r[9] if r[9] is not None else '', location='Kantartzi 2026 Table S2'))

# Hwang & Lee Table S2 (previous lodging QTL), from the supplement PDF text
try:
    import pypdf
    t = '\n'.join(p.extract_text() for p in pypdf.PdfReader(glob.glob(f'{P}/PMC6484036/supplementary/*.pdf')[0]).pages)
    t = t[t.index('Supplemental Table 2'):]
    t = t[:t.index('Supplemental Table 3')] if 'Supplemental Table 3' in t else t
    t = re.sub(r'(\d)\n(\d)', r'\1\2', t)
    for m in re.finditer(r'([A-Z][A-Za-z\-]+ et al\.) (\d{4}[ab]?) (\d{2}) (\S+) ([\d.]+) (LOD = [\d.]+|P [≤=<] [\d.]+|[\d.]+)? ?([\d.]+)? (\S+) (\S+)', t):
        INQ.append(dict(source_paper_doi=PAPERS['PMC6484036']['doi'], study_key=f'LOD-{m.group(1)} {m.group(2)}', study_authors=m.group(1),
                        study_year=m.group(2)[:4], study_title='', trait='Lodging', locus_name=f'{m.group(1).split()[0]}{m.group(2)}-{m.group(4)}',
                        chromosome=int(m.group(3)), marker_left=m.group(8), marker_right=m.group(9), start_bp='', end_bp='', assembly='',
                        peak_cM=m.group(5), start_cM='', end_cM='', lod=(m.group(6) or '').replace('LOD = ', '') if 'LOD' in (m.group(6) or '') else '',
                        pve=float(m.group(7)) * 100 if m.group(7) else '', marker_peak=m.group(4), location='Hwang & Lee 2019 Table S2'))
except Exception as e:
    print('Hwang Table S2 not parsed:', e)

# ---------------------------------------------------------------------------------------------------
# Source studies of every meta-QTL paper
def jats_refs(pmc):
    x = open(f'{P}/{pmc}/fulltext.xml').read()
    out = {}
    for m in re.finditer(r'<ref id="([^"]+)"[^>]*>(.*?)</ref>', x, re.S):
        body = m.group(2)
        lab = re.search(r'<label>(\d+)', body)
        doi = re.search(r'pub-id-type="doi">([^<]+)<', body)
        txt = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', re.sub(r'<label>.*?</label>', '', body))).strip()
        key = lab.group(1) if lab else re.sub(r'\D', '', m.group(1))
        out[key] = dict(text=txt, doi=(doi.group(1).strip().lower() if doi else ''))
    return out


SRC = []
# SDS: Table S1 (studies with titles)
for k, r in s1.items():
    if r[1] and r[1] != 'Authors':
        SRC.append(dict(paper='PMC13567664', study=f'{r[1]} {r[2]}', title=r[3] or '', year=r[2], use=r[7] or '', citation=''))
# Van & McHale: Table S1
for r in xl(f'{P}/PMC5486003/supp_x/ijms-196880-suppletables/SuppleTables.xlsx', 'Table S1')[4:]:
    if r and r[0] is not None and r[1] and str(r[0]).strip().isdigit():
        SRC.append(dict(paper='PMC5486003', study=f'{str(r[1]).split(",")[0]} {r[2]}', title=r[3] or '', year=r[2], use='', citation=r[4] or ''))
# Kumar: numbered reference list in Table S1 PDF
try:
    import pypdf
    t = '\n'.join(p.extract_text() for p in pypdf.PdfReader(f'{P}/PMC9818467/supp_x/Table S 1.pdf').pages)
    t = re.sub(r'Commented \[[^\]]+\]:.*?(?=\n\d+\. |\Z)', '', t, flags=re.S)
    refs = re.split(r'\n(?=\d{1,2}\. [A-Z])', t[t.find('\n1. '):])
    for ref in refs:
        m = re.match(r'(\d{1,2})\. (.+)', ref.replace('\n', ' '), re.S)
        if m:
            y = re.search(r'\b(19|20)\d\d\b', m.group(2))
            SRC.append(dict(paper='PMC9818467', study=m.group(2)[:40], title='', year=y.group(0) if y else '', use='', citation=re.sub(r'\s+', ' ', re.sub(r'-\s+(?=[a-z])', '', m.group(2))).strip()))
except Exception as e:
    print('Kumar refs not parsed:', e)
# Hwang & Lee: Table 3 reference numbers -> JATS ref list
hr = jats_refs('PMC6484036')
for n in sorted({r[0] for r in tsv('PMC6484036', 3)[2:] if r and r[0].isdigit()}, key=int):
    ref = hr.get(n, {})
    y = re.search(r'\b(19|20)\d\d\b', ref.get('text', ''))
    SRC.append(dict(paper='PMC6484036', study=ref.get('text', n)[:40], title='', year=y.group(0) if y else '', use='', citation=ref.get('text', ''), doi=ref.get('doi', '')))


def crossref(q, title, year):
    key = q[:300]
    if key not in cache:
        url = 'https://api.crossref.org/works?' + urllib.parse.urlencode({'query.bibliographic': q[:300], 'rows': 5, 'select': 'DOI,title,issued,author,container-title'})
        for a in range(3):
            try:
                with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': UA}), timeout=60) as r:
                    cache[key] = json.load(r)['message']['items']; break
            except Exception:
                time.sleep(3 * (a + 1))
        else:
            cache[key] = None
        time.sleep(0.15)
    best = None
    norm = lambda x: re.sub(r'[^a-z0-9 ]', ' ', re.sub(r'<[^>]+>', '', (x or '').lower()))
    qn = set(norm(title or q).split())
    first = re.match(r'\W*(?:\d+\.\s*)?([A-Za-z\u00C0-\u024F\-]+)', q)
    first = norm(first.group(1)).strip() if first else ''
    for it in cache[key] or []:
        t = (it.get('title') or [''])[0]
        y = ((it.get('issued') or {}).get('date-parts') or [[None]])[0][0]
        tn = [w for w in norm(t).split() if len(w) > 2]
        if len(tn) < 3:
            continue
        sim = sum(1 for w in tn if w in qn) / len(tn)
        fam = [norm(a.get('family', '')).strip() for a in (it.get('author') or [])]
        aok = not first or not fam or any(first == f or first in f.split() for f in fam)
        yok = not year or not y or abs(int(str(year)[:4]) - int(y)) <= 1
        strong = bool(first and fam and first in fam[:1] and year and y and int(str(year)[:4]) == int(y))
        if yok and aok and (sim >= 0.85 or (strong and sim >= 0.6)) and (not best or sim > best[1]):
            best = (it['DOI'].lower(), sim, t, y)
    return best


JREFS = {}
have = {}
for f in ('public/data/qtl.csv', 'public/data/metaqtl.csv'):
    for r in csv.DictReader(open(os.path.join(ROOT, f))):
        d = re.sub(r'^https?://(dx\.)?doi\.org/', '', (r.get('doi') or '').lower()).strip()
        if d:
            have[d] = have.get(d, 0) + 1
for i, s in enumerate(SRC):
    if not s.get('doi'):
        q = s['citation'] if s['citation'] and len(s['citation']) > 40 else f"{s['study']} {s['title']} {s.get('citation', '')}"
        b = crossref(q, s['title'], s['year'])
        s['doi'] = b[0] if b else ''
        s['matched_title'] = b[2] if b else ''
        s['match_score'] = round(b[1], 2) if b else ''
    if not s['doi']:
        # fall back to the meta-QTL paper's own reference list: same first-author surname and year
        fa = re.match(r'\W*(?:\d+\.\s*)?([A-Za-z\u00C0-\u024F\-]+(?: [a-z]+ [A-Z][a-z]+)?)', s['study'])
        yr = str(s['year'] or '')[:4]
        if fa and yr:
            refs = JREFS.setdefault(s['paper'], jats_refs(s['paper']))
            hits = [v for v in refs.values() if re.match(r'\W*' + re.escape(fa.group(1).split()[0]), v['text']) and re.search(r'\b' + yr + r'\b', v['text'])]
            if len(hits) == 1:
                s['citation'] = s['citation'] or hits[0]['text']
                if hits[0]['doi']:
                    s['doi'], s['matched_title'], s['match_score'] = hits[0]['doi'], 'from reference list', 1
                else:
                    b = crossref(hits[0]['text'], '', yr)
                    if b:
                        s['doi'], s['matched_title'], s['match_score'] = b[0], b[2], round(b[1], 2)
    s['records_in_db'] = have.get(s['doi'], 0) if s['doi'] else 0
    s['paper_doi'] = PAPERS[s['paper']]['doi']
    if i % 40 == 0:
        json.dump(cache, open(CACHE, 'w'))
json.dump(cache, open(CACHE, 'w'))

os.makedirs(OUT, exist_ok=True)
for name, rows in (('metaqtl_literature.csv', MQ), ('metaqtl_input_qtl.csv', INQ), ('metaqtl_source_studies.csv', SRC)):
    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    with open(os.path.join(OUT, name), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
from collections import Counter
print('meta-QTL:', Counter(r['paper_pmcid'] for r in MQ))
print('input QTL:', Counter(r['source_paper_doi'] for r in INQ))
print('source studies:', len(SRC), 'resolved DOI:', sum(1 for s in SRC if s['doi']), 'already in DB:', sum(1 for s in SRC if s['records_in_db']))
for p in PAPERS:
    ss = [s for s in SRC if s['paper'] == p]
    print(f'  {p}: {len(ss)} studies, {sum(1 for s in ss if s["doi"])} with DOI, {sum(1 for s in ss if s["records_in_db"])} in DB')
