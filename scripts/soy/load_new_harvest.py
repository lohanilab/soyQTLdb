#!/usr/bin/env python3
"""Add the newly mined loci (data/curated/new_harvest/soybean_{loci,studies}.csv) to the site tables.

Run after export_site.py and before the derived scripts (see rebuild_all.sh). It can be run again at any time:
records it added earlier (ids SNH#####, taken from the harvest's locus number) are removed first.

- public/data/qtl.csv and data/curated/loci.csv get the new records; the multi-trait, publication, candidate-gene,
  PGDD-index and home-profile files are brought up to date for these records only.
- Studies whose records REPLACE earlier ones are listed in REPLACE.
- A study already on the site is compared on trait + marker + position + environment; repeats are left out.
- Placement on Wm82.a4: array marker found in the LIS gnm4/gnm2 marker sets, else the position published on a4,
  a2 or a1 (the last two through data/liftover). A position on any other assembly, on an assembly the paper does
  not name, or in cM only keeps its published form and has no map position.
"""
import bisect, csv, glob, gzip, json, os, re, sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lift import Liftover      # noqa: E402
from traits import category    # noqa: E402
from regions import LEN        # noqa: E402

CUR, OUT = ROOT / 'data/curated', ROOT / 'public/data'
HARV = CUR / 'new_harvest'
PFX = 'SNH'
REPLACE = {'SOY018'}
SUGGESTIVE = {'SOY013': 'suggestive: permissive threshold'}
LOGP = {'SOY001', 'SOY002', 'SOY005', 'SOY007', 'SOY008', 'SOY009', 'SOY015'}   # p_value column holds -log10(P)
ASM = {'Glyma.w82.a1': 'a1', 'Wm82.a1': 'a1', 'Wm82.a2.v1': 'a2', 'Wm82.a2': 'a2', 'Glyma.Wm82.a2': 'a2',
       'Gmax_Wm82.a2.v1': 'a2', 'Williams82.v4': 'a4', 'Glyma4.0': 'a4'}
CAT = {'SOY001': 'Abiotic stress tolerance', 'SOY002': 'Abiotic stress tolerance', 'SOY003': 'Seed composition (other)',
       'SOY004': 'Root and nodulation', 'SOY005': 'Abiotic stress tolerance', 'SOY006': 'Abiotic stress tolerance',
       'SOY007': 'Abiotic stress tolerance', 'SOY008': 'Insect resistance', 'SOY009': 'Insect resistance',
       'SOY010': 'Insect resistance', 'SOY011': 'Physiology', 'SOY013': 'Seed composition (other)',
       'SOY014': 'Abiotic stress tolerance', 'SOY015': 'Abiotic stress tolerance', 'SOY016': 'Abiotic stress tolerance'}

TRAIT_CAT = [(r'^pod (width|length|thickness)', 'Plant morphology'), (r'water content in pods', 'Physiology'),
             (r'productive pods|seed weight per plant|seed numbers per plant', 'Yield')]


def read(p):
    with open(p, newline='', encoding='utf-8') as f:
        r = csv.DictReader(f)
        return list(r), r.fieldnames


def write(p, fields, rows):
    with open(p, 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fields, extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)


def bare(d):
    return re.sub(r'^https?://(dx\.)?doi\.org/', '', (d or '').strip()).lower()


def num(s):
    s = (s or '').replace(',', '').replace('\u2212', '-').strip().rstrip('%').strip()
    s = re.sub(r'\s*[x\u00d7]\s*10\s*\^?', 'e', s)
    try:
        return float(s)
    except ValueError:
        return None


def bp(s):
    v = num(s)
    return int(v) if v is not None else None


def gm(s):
    m = re.match(r'^(?:chr|gm|chromosome)?\s*0?(\d{1,2})\b', (s or '').strip(), re.I)
    return f'Gm{int(m[1]):02d}' if m and 1 <= int(m[1]) <= 20 else ''


lifts = {'a1': Liftover('Wm82a1_to_a4'), 'a2': Liftover('Wm82a2_to_a4')}


def load_markers():
    mk = {}
    def rd(path):
        for line in gzip.open(path, 'rt'):
            f = line.rstrip('\n').split('\t')
            m = re.search(r'Gm(\d+)$', f[0]) if len(f) >= 9 and not line.startswith('#') else None
            if m:
                at = dict(kv.split('=', 1) for kv in f[8].split(';') if '=' in kv)
                yield [n.lower() for n in [at.get('Name')] + at.get('alias', '').split(',') if n], f'Gm{m[1]}', int(f[3])
    base = ROOT / 'data/raw/legumeinfo/markers'
    for p in sorted(glob.glob(str(base / 'Wm82.gnm4.*' / '*.gff3.gz'))):
        for ns, c, x in rd(p):
            for n in ns:
                mk.setdefault(n, (c, x, 'marker on a4'))
    for p in sorted(glob.glob(str(base / 'Wm82.gnm2.*' / '*.gff3.gz'))):
        for ns, c, x in rd(p):
            if any(n in mk for n in ns):
                continue
            q = lifts['a2'].lift(c, x)
            if q is not None:
                for n in ns:
                    mk.setdefault(n, (c, q, 'marker on a4 (gnm2 lifted)'))
    return mk


MRK = load_markers()
assert len(MRK) > 50000, 'marker sets missing'
H, _ = read(HARV / 'soybean_loci.csv')
ST = {s['study_id']: s for s in read(HARV / 'soybean_studies.csv')[0]}
assert all(ST[r['study_id']]['doi'] for r in H)
Q, QF = read(OUT / 'qtl.csv')
L, LF = read(CUR / 'loci.csv')
old = {r['id'] for r in Q if r['id'].startswith(PFX)}
rep_doi = {bare(ST[s]['doi']) for s in REPLACE}
replaced = {r['id'] for r in Q if r['id'] not in old and bare(r['doi']) in rep_doi}
gone = old | replaced
before = len(Q) - len(old)
Q = [r for r in Q if r['id'] not in gone]
L = [r for r in L if not r['record_id'].startswith(PFX) and r['record_id'] not in gone and bare(r['doi']) not in rep_doi]
live = {(bare(r['doi']), r['parameter'].lower(), r['associated_markers'].lower(), r['position_interval'], r['treatment'].lower()) for r in Q}
live_doi = {bare(r['doi']) for r in Q}

skip, seen, place_n, notes = Counter(), set(), Counter(), Counter()
newq, newl = [], []
for r in H:
    st, sid = ST[r['study_id']], r['study_id']
    full = tuple(r[k] for k in r if k not in ('locus_id',))
    if full in seen:
        skip['identical row repeated in the source table'] += 1
        continue
    seen.add(full)
    chrom = gm(r['chromosome'])
    s, e, p = bp(r['start_bp']), bp(r['end_bp']), bp(r['peak_bp'])
    if s and e and s > e:
        s, e = e, s
    asm = r['reference_genome'].strip()
    key = ASM.get(asm)
    mks = [m.strip() for m in re.split(r'[;,]\s*', r['marker']) if m.strip()]
    plo = phi = None
    how = ''
    if chrom:
        hit = MRK.get(mks[0].lower()) if len(mks) == 1 and not (s and e) else None
        if hit and hit[0] == chrom:
            plo = phi = hit[1]
            how = hit[2]
        elif hit:
            notes['marker on another chromosome, not used'] += 1
        if plo is None and key and (p or s):
            a, b = (s, e) if s and e else (p or s, p or s)
            if key == 'a4':
                plo, phi, how = a, b, 'published on a4'
            else:
                x, y, flag = lifts[key].lift_interval(chrom, a, b)
                if x and not flag:
                    plo, phi, how = x, y, f'lifted Wm82.{key} -> a4'
                else:
                    how = f'not placed: {flag or "no alignment"}'
        elif plo is None and key == 'a4' and len(mks) == 1 and (m := re.match(r'^Gm(\d\d)_(\d{4,})$', mks[0])) and f'Gm{m[1]}' == chrom:
            plo = phi = int(m[2])      # SNP named by its position on the stated assembly
            how = 'published on a4 (marker name)'
    if plo is not None and phi > LEN[chrom]:
        notes[f'{sid}: past the chromosome end, not placed'] += 1
        plo = phi = None
        how = 'not placed: past the chromosome end'
    if plo is None and not how:
        how = ('not placed: published in cM' if r['position_cM'] and not (s or p) else
               f'not placed: published on {asm}' if asm and (s or p) else
               'not placed: assembly not named in the paper' if (s or p) else 'not placed')
    place_n[how] += 1
    at = (f'{s}-{e}' if s and e else str(p or s or ''))
    where = []
    if at:
        where.append(f"{r['chromosome'].strip()}:{at}" + (f' (peak {p})' if p and s and e else '') + f" ({asm or 'assembly not named in the paper'})")
    if r['position_cM'].strip():
        where.append(f"chromosome {r['chromosome'].strip()}: {r['position_cM'].strip()} cM")
    pv = num(r['p_value'])
    ptxt = ''
    if r['p_value'].strip():
        if sid in LOGP:
            assert pv is not None and pv > 1, r
            ptxt, pv = f"published -log10(P) {r['p_value']}", 10 ** -pv
        elif pv is None or not 0 <= pv <= 1:
            ptxt, pv = f"published P {r['p_value']}", None
    cat = CAT.get(sid) or next((c for rx, c in TRAIT_CAT if re.search(rx, r['trait'], re.I)), None) or category(r['trait'], r['trait_original'])
    meth = r['method'].strip()
    gwas = 'gwas' in r['record_type'].lower()
    if gwas and 'gwas' not in meth.lower():
        meth = f'GWAS ({meth})' if meth else 'GWAS'
    if sid in SUGGESTIVE:
        meth += f'; {SUGGESTIVE[sid]}'
    # a purely numeric clone id would be read as base pairs by the region rules
    shown = ', '.join(f'DArT {m}' if re.fullmatch(r'\d{5,}', m) else m for m in mks)
    iv = '' if plo is None else (str(plo) if plo == phi else f'{plo}-{phi}')
    ttl = st['title'].strip().rstrip('.')
    ref = f"{st['first_author']} et al. ({st['year']}) {ttl}. {st['journal']}".strip()
    k = (bare(st['doi']), r['trait'].lower(), shown.lower(), iv, r['environment'].lower())
    if k[0] in live_doi and k in live:
        skip['already on the site (trait, marker, position, environment)'] += 1
        continue
    rid = PFX + re.search(r'_L(\d+)$', r['locus_id'])[1].zfill(5)
    ev = '; '.join(x for x in (r['source'].strip(), f"trait as published: {r['trait_original'].strip()}" if r['trait_original'].strip() else '', ptxt) if x)
    url = f"https://europepmc.org/article/PMC/{st['pmcid']}" if st['pmcid'] else f"https://doi.org/{st['doi']}"
    pve, pvs = num(r['pve']), f'{pv:.4g}' if pv is not None else ''
    q = dict.fromkeys(QF, '')
    q.update(id=rid, species='Glycine max', trait=cat, parameter=r['trait'].strip(), cross=r['population'].strip(), method=meth,
             qtl_name=r['locus_name'].strip() or shown, chromosome=chrom, position_interval=iv, associated_markers=shown,
             pve=f'{pve:.4g}' if pve is not None else r['pve'].strip(), candidate_gene=r['candidate_gene'].strip(), reference=ref,
             doi=f"https://doi.org/{st['doi']}", year=st['year'], source_file=f"Literature ({st['pmcid'] or st['doi']})",
             treatment=r['environment'].strip(), record_type='GWAS' if gwas else 'QTL',
             lod=r['lod'].strip(), p_value=pvs, additive_effect=r['additive_effect'].replace('\u2212', '-').strip(),
             placement=how, published_position='; '.join(where), source_url=url, evidence=ev)
    newq.append(q)
    lo = dict.fromkeys(LF, '')
    lo.update(record_id=rid, source='Literature', record_type='GWAS' if gwas else 'QTL', locus_name=q['qtl_name'], trait=q['parameter'],
              trait_category=cat, trait_original=r['trait_original'], chromosome=chrom if iv else '', start_bp=plo or '', end_bp=phi or '',
              peak_bp=(plo if plo == phi else '') or '', placement=how, published_chromosome=r['chromosome'], published_start=s or p or '',
              published_end=e or '', published_peak=p or '', published_assembly=asm, lod=q['lod'], p_value=pvs, pve=q['pve'],
              additive_effect=q['additive_effect'], markers=shown.replace(', ', ';'), population=q['cross'], environment=q['treatment'],
              method=meth, doi=st['doi'], year=st['year'], reference=ref, collection=st['pmcid'], source_url=url, evidence_locator=ev,
              note=r['note'], candidate_gene=q['candidate_gene'])
    newl.append(lo)

loc = defaultdict(set)
for q in newq:
    loc[q['doi'], q['chromosome'], q['associated_markers'] or q['position_interval']].add(q['trait'])
for q in newq:
    n = len(loc[q['doi'], q['chromosome'], q['associated_markers'] or q['position_interval']])
    q.update(multi_trait='yes' if n > 1 else 'no', n_traits=n)
Q += newq
assert len({r['id'] for r in Q}) == len(Q), 'duplicate ids'
write(OUT / 'qtl.csv', QF, Q)
write(CUR / 'loci.csv', LF, L + newl)

# ---- tables export_site.py writes, updated for these records only -------------------------------------------
new_ids = {q['id'] for q in newq}
mt, MTF = read(OUT / 'multitrait_within_study.csv')
mt = [r for r in mt if not (set(r['record_ids'].split(';')) & gone) and bare(r['doi']) not in rep_doi]
g = defaultdict(list)
for q in newq:
    if q['multi_trait'] == 'yes':
        g[q['doi'], q['chromosome'], q['associated_markers'] or q['position_interval']].append(q)
k0 = max([int(r['mt_id'][2:]) for r in mt] or [0])
for j, (_, rs) in enumerate(sorted(g.items()), k0 + 1):
    a = rs[0]
    mt.append(dict(mt_id=f'MT{j:04d}', species=a['species'], chromosome=a['chromosome'], associated_markers=a['associated_markers'],
                   position_interval=a['position_interval'], n_traits=len({x['parameter'] for x in rs}),
                   traits='; '.join(sorted({x['parameter'] for x in rs})), categories='; '.join(sorted({x['trait'] for x in rs})),
                   n_records=len(rs), qtl_names='; '.join(sorted({x['qtl_name'] for x in rs}))[:300], method=a['method'],
                   reference=a['reference'], doi=a['doi'], year=a['year'], record_ids=';'.join(x['id'] for x in rs)))
write(OUT / 'multitrait_within_study.csv', MTF, mt)

cg, CGF = read(OUT / 'candidate_genes.csv')
mine = {bare(s['doi']) for s in ST.values()}
cg = [r for r in cg if bare(r['doi']) not in mine]
j = max([int(r['id'][2:]) for r in cg] or [0])
sugg = {bare(ST[s]['doi']) for s in SUGGESTIVE}   # ranked lists behind a permissive threshold are not reported candidates
for q in newq:
    if bare(q['doi']) in sugg:
        continue
    for gene in sorted(set(re.findall(r'Glyma\.\d{2}G\d{6}', q['candidate_gene']))):
        j += 1
        cg.append(dict(id=f'CG{j:04d}', gene=gene, gene_type='Glyma (Wm82.a4)', chromosome=f'Gm{gene[6:8]}', position='', trait=q['trait'],
                       qtl_name=q['qtl_name'], records=1, record_types=q['record_type'], reference=q['reference'], doi=q['doi']))
write(OUT / 'candidate_genes.csv', CGF, cg)

pb, PF = read(OUT / 'publications.csv')
by = defaultdict(list)
for q in newq:
    by[bare(q['doi'])].append(q)
at = {bare(r['doi']): r for r in pb}
j = max(int(r['id'][1:]) for r in pb)
for s in ST.values():
    rs = by.get(bare(s['doi']))
    if not rs:
        continue
    r = at.get(bare(s['doi']))
    if r is None:
        j += 1
        r = dict.fromkeys(PF, '')
        r.update(id=f'P{j:04d}', doi=f"https://doi.org/{s['doi']}", authors=s['first_author'] + ' et al.', type='research article',
                 species='Glycine max', url=f"https://doi.org/{s['doi']}")
        pb.append(r)
    r.update(title=s['title'], journal=s['journal'], year=s['year'], records=len(rs), record_types=', '.join(sorted({x['record_type'] for x in rs})),
             top_trait=Counter(x['trait'] for x in rs).most_common(1)[0][0])
pb.sort(key=lambda r: -int(r['records'] or 0))
write(OUT / 'publications.csv', PF, pb)

genes = defaultdict(set)
for line in gzip.open(ROOT / 'data/raw/annotation/glyma.Wm82.gnm4.ann1.T8TQ.gene_models_main.bed.gz', 'rt'):
    f = line.split('\t')
    m = re.search(r'\.Gm(\d+)$', f[0])
    if m:
        genes[f'Gm{m[1]}'].add((int(f[1]), int(f[2]), re.sub(r'^.*ann1\.', '', f[6].strip())))
genes = {c: sorted(v) for c, v in genes.items()}
idx = OUT / 'pgdd_qtl_index.tsv.gz'
# some references hold line breaks, which cut a row of the index in three: join them again
lines = re.sub(r'\s*\n(?!Glyma_)\s*', ' ', gzip.open(idx, 'rt').read().rstrip('\n')).split('\n')
keep = [lines[0]] + [x for x in lines[1:] if x.split('\t')[2] not in gone and bare(x.split('\t')[-1]) not in rep_doi]
n0 = len(keep)
for q in newq:
    if not q['position_interval']:
        continue
    a, _, b = q['position_interval'].partition('-')
    s, e = int(a), int(b or a)
    if e - s > 5_000_000:
        continue
    lst = genes[q['chromosome']]
    for gs, ge, gid in lst[bisect.bisect_left(lst, (s - 200_000,)):]:
        if gs > e:
            break
        if ge >= s:
            gid0 = gid
            keep.append('\t'.join([f'Glyma_{gid0}.1', gid0, q['id'], q['record_type'], q['trait'], q['parameter'], q['chromosome'],
                                   str(s), str(e), q['reference'], q['doi']]))
with gzip.open(idx, 'wt') as f:
    f.write('\n'.join(keep) + '\n')

# Home page figure: studies per 2-Mb bin (records up to 20 Mb wide, at their midpoint)
B = 2_000_000
bins = {c: [set() for _ in range(-(-n // B))] for c, n in LEN.items()}
for r in Q:
    m = re.match(r'^(\d+)(?:-(\d+))?$', r['position_interval'])
    if not m or r['chromosome'] not in bins:
        continue
    a, b = int(m[1]), int(m[2] or m[1])
    if abs(b - a) <= 20e6 and max(a, b) <= LEN[r['chromosome']]:
        bins[r['chromosome']][int((a + b) / 2 // B)].add(bare(r['doi']) or r['reference'].lower())
(OUT / 'home_profile.json').write_text(json.dumps({'bin': B, 'lengths': LEN, 'studies': {c: [len(x) for x in v] for c, v in bins.items()}}, separators=(',', ':')))

print(f'harvest {len(H)} = added {len(newq)} + skipped {sum(skip.values())} {dict(skip)}')
print(f'qtl.csv {before} -> {len(Q)} ({len(replaced)} replaced); placed on the map {sum(bool(q["position_interval"]) for q in newq)}')
print('placement', dict(place_n)); print('notes', dict(notes)); print('PGDD links added', len(keep) - n0)
print('categories', dict(Counter(q['trait'] for q in newq)))
