"""Machine extraction of QTL / GWAS locus tables from open-access soybean papers.

Reads papers/<PMCID>/tables/*.tsv (typeset tables, captions in tables.json) and papers/<PMCID>/supp_tables/*.tsv
(supplements normalised by extract_supplements.py). A table is taken as a locus table when its header has a
chromosome column, a position or marker column, and a statistic (LOD, PVE/R2, P or -log10 P) or a QTL-name
column. Each row becomes one record with full provenance; nothing is interpreted beyond column mapping,
unit handling and filling down merged cells.

Placement on Wm82.a4: a marker ID with a known a4 position wins; otherwise the reported bp position is lifted
from the assembly named in the paper (Wm82.a2 / ZH13 gnm2) or kept if the paper used a4; otherwise unplaced.

Output: data/curated/literature_auto.csv, data/curated/literature_auto_tables.csv (one row per table seen,
with the decision), data/curated/literature_auto_papers.csv (per paper: assembly found, records).
"""
import csv
import glob
import json
import os
import re
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
LIT = os.path.join(ROOT, 'data', 'literature')
OUT = os.path.join(ROOT, 'data', 'curated')
csv.field_size_limit(10**8)


def norm(h):
    return re.sub(r'\s+', ' ', str(h or '').replace('\u2212', '-').strip()).lower()


COL = [  # (field, regex on normalised header); first match wins per column
    ('lod', r'^lod|lod score|^lod value'),
    ('neglog10p', r'-?log\s*10\s*\(?p|−log|^-log|log10\(p\)|^logp|-lg\(?p'),
    ('p_value', r'^p[ -]?value|^p$|^p \(|^pvalue|p-val'),
    ('pve', r'pve|r2|r\^2|r²|phenotypic variance|variance explained|^r 2|expl'),
    ('additive', r'^add|additive|^a$|effect'),
    ('qtl_name', r'^qtl|qtl name|^locus|^qtn|^loci|mqtl|^name'),
    ('trait', r'^trait|^traits|phenotype'),
    ('chromosome', r'^chr|chromosome|^lg|linkage group|^gm$|^chrom'),
    ('cm_interval', r'(support|confidence) interval.*cm|ci.*cm|interval \(cm\)|^interval.*cm'),
    ('bp_interval', r'interval|region|physical (?:position|interval)|range'),
    ('start', r'^start|left border|from'),
    ('end', r'^end|right border|^to$'),
    ('peak_cm', r'(peak|position|pos)\.?.*cm|^cm$|genetic position'),
    ('position', r'^position|^pos|physical|location|^bp|peak|^snp position|coordinate'),
    ('marker_left', r'left (?:flanking )?marker|left marker|marker interval|flanking marker'),
    ('marker_right', r'right (?:flanking )?marker|right marker'),
    ('marker', r'^snp|marker|^snp id|^snp name|^lead snp|^peak snp|^peak marker|^id$'),
    ('environment', r'^env|environment|location|year|^site'),
    ('method', r'^method|model'),
]
DROP_TABLE = re.compile(r'descriptive|statistic(?:s)? of|anova|analysis of variance|heritabilit|correlation|primer|accession|germplasm|summary of (?:the )?phenotyp|gene ontology|go term|enrichment', re.I)


def map_columns(header):
    m = {}
    for i, h in enumerate(header):
        n = norm(h)
        if not n:
            continue
        for f, rx in COL:
            if f in m.values() and f not in ('marker',):
                continue
            if re.search(rx, n):
                if f == 'position' and re.search(r'\bcm\b', n):
                    f = 'peak_cm'
                if f in m.values():
                    continue
                m[i] = f
                break
    return m


def is_locus_table(fields, caption):
    f = set(fields.values())
    has_chr = 'chromosome' in f
    has_pos = bool(f & {'position', 'start', 'bp_interval', 'peak_cm', 'cm_interval', 'marker', 'marker_left'})
    has_stat = bool(f & {'lod', 'pve', 'p_value', 'neglog10p', 'qtl_name', 'additive'})
    return has_chr and has_pos and has_stat and not DROP_TABLE.search(caption or '')


NUM = re.compile(r'-?\d[\d,]*\.?\d*(?:[eE]-?\d+)?')


def fnum(s):
    s = str(s or '').replace('\u2212', '-').replace('−', '-').strip()
    m = re.search(r'(-?\d+(?:\.\d+)?)\s*[x×]\s*10\s*\^?\s*(-?\d+)', s)  # 3.2 x 10^-5
    if m:
        return float(m.group(1)) * 10 ** int(m.group(2))
    m = NUM.search(s)
    if not m:
        return None
    try:
        return float(m.group(0).replace(',', ''))
    except ValueError:
        return None


def to_bp(v, header):
    n = norm(header)
    x = fnum(v)
    if x is None:
        return None
    if 'mb' in n or (x < 300 and '.' in str(v) and 'bp' not in n and 'kb' not in n):
        return int(round(x * 1e6))
    if 'kb' in n:
        return int(round(x * 1e3))
    return int(round(x)) if x >= 1000 else None


def interval(v, header):
    s = str(v or '').replace('\u2013', '-').replace('—', '-').replace('..', '-').replace('~', '-')
    nums = [fnum(t) for t in re.split(r'\s*[-–]\s*|\s+to\s+|,\s+', s) if fnum(t) is not None]
    if len(nums) >= 2:
        a, b = nums[0], nums[1]
        unit_mb = 'mb' in norm(header) or (max(a, b) < 300 and 'cm' not in norm(header))
        if 'cm' in norm(header):
            return None, None, (min(a, b), max(a, b))
        k = 1e6 if unit_mb else 1
        return int(min(a, b) * k), int(max(a, b) * k), None
    return None, None, None


def chrom(v):
    s = str(v or '')
    m = re.search(r'(?:gm|chr|chromosome)?\s*0*(\d{1,2})\b', s, re.I)
    if m and 1 <= int(m.group(1)) <= 20:
        return f'Gm{int(m.group(1)):02d}'
    lg = re.sub(r'[^A-Za-z0-9]', '', s).upper()
    std = {'A1': 5, 'A2': 8, 'B1': 11, 'B2': 14, 'C1': 4, 'C2': 6, 'D1A': 1, 'D1B': 2, 'D2': 17, 'E': 15, 'F': 13,
           'G': 18, 'H': 12, 'I': 20, 'J': 16, 'K': 9, 'L': 19, 'M': 7, 'N': 3, 'O': 10}
    return f'Gm{std[lg]:02d}' if lg in std else None


def assembly_of(text):
    t = text
    if re.search(r'Wm82\.a4|Wm82 ?v4|Glycine_max_v4|assembly v4|a4\.v1|version 4\.0', t, re.I):
        return 'a4'
    if re.search(r'Wm82\.a2|Wm82 ?v2|Glycine_max_v2|Gmax_275|a2\.v1|Wm82\.v2|version 2\.0|Glyma\.Wm82\.a2', t, re.I):
        return 'a2'
    if re.search(r'Wm82\.a1|Glyma1\.0|Glyma1\.01|Gmax_109|version 1\.0|Glyma\d\dg\d{5}', t, re.I):
        return 'a1'
    if re.search(r'ZH13|Zhonghuang ?13', t, re.I):
        return 'ZH13'
    return ''


# Paper-level assembly decided by scripts/soy/infer_assembly.py, which counts every assembly named in the
# full text and keeps the sentence it was found in. It replaces the first-match guess of assembly_of() at
# paper level, which gave a4 to any paper that named both a2 and a4.
PAPER_ASM = {}
_pa = os.path.join(ROOT, 'data', 'literature', 'paper_assembly.tsv')
if os.path.exists(_pa):
    import csv as _csv
    for _r in _csv.DictReader(open(_pa), delimiter='\t'):
        if _r['assembly']:
            PAPER_ASM[_r['pmcid']] = {'zh13': 'ZH13'}.get(_r['assembly'], _r['assembly'])


def read_tsv(path):
    try:
        with open(path, newline='', encoding='utf-8', errors='replace') as fh:
            return [r for r in csv.reader(fh, delimiter='\t')]
    except Exception:
        return []


def header_row(rows):
    """First of the first 6 rows that maps a chromosome column (supplement sheets often carry a title row)."""
    for i, r in enumerate(rows[:6]):
        if 'chromosome' in map_columns(r).values():
            return i
    return 0


def tables_of(pdir):
    caps = {}
    tj = os.path.join(pdir, 'tables', 'tables.json')
    if os.path.exists(tj):
        try:
            for t in json.load(open(tj)):
                caps[t['file']] = (t.get('label', ''), (t.get('caption') or '') + ' ' + (t.get('footnote') or ''))
        except Exception:
            pass
    for p in sorted(glob.glob(os.path.join(pdir, 'tables', '*.tsv'))):
        yield p, *caps.get(os.path.basename(p), ('', ''))
    for p in sorted(glob.glob(os.path.join(pdir, 'supp_tables', '*.tsv'))):
        yield p, 'Supplement ' + os.path.basename(p), ''


def main():
    from build_records import marker_pos, classify, a2lift, a1lift, zh, pub_fields  # reuse indices (slow import)
    cands = {r['pmcid']: r for r in csv.DictReader(open(os.path.join(LIT, 'candidates.tsv')), delimiter='\t') if r['pmcid']}
    recs, tabs, papers = [], [], []
    for pdir in sorted(glob.glob(os.path.join(LIT, 'papers', 'PMC*'))):
        pmc = os.path.basename(pdir)
        meta = cands.get(pmc, {})
        txt = ''
        fx = os.path.join(pdir, 'fulltext.xml')
        if os.path.exists(fx):
            txt = re.sub(r'<[^>]+>', ' ', open(fx, encoding='utf-8', errors='replace').read())
        asm_paper = PAPER_ASM.get(pmc) or assembly_of(txt)
        doi, year, ref = pub_fields(meta.get('publication_id'), meta.get('doi'))
        n_p = 0
        for path, label, caption in tables_of(pdir):
            rows = read_tsv(path)
            if len(rows) < 2:
                continue
            hi = header_row(rows)
            header = rows[hi]
            fields = map_columns(header)
            ok = is_locus_table(fields, caption)
            tabs.append({'pmcid': pmc, 'table': os.path.relpath(path, LIT), 'label': label, 'caption': caption[:300],
                         'n_rows': len(rows) - hi - 1, 'columns': ';'.join(f'{header[i]}={f}' for i, f in fields.items()),
                         'locus_table': 'Y' if ok else 'N'})
            if not ok:
                continue
            asm = assembly_of(caption) or asm_paper
            cap_trait = ''
            m = re.search(r'(?:for|with|of|controlling|underlying|associated with|related to)\s+([^.;]{3,80}?)(?:\s+in\b|\s+across\b|\s+using\b|\.|;|$)', caption, re.I)
            if m:
                cap_trait = m.group(1).strip()
            fill = {}
            rtype = 'GWAS' if (set(fields.values()) & {'neglog10p', 'p_value'} and 'lod' not in fields.values()) or re.search(r'gwas|association|snp', caption, re.I) else 'QTL'
            for k, r in enumerate(rows[hi + 1:], start=hi + 2):
                if not any(c.strip() for c in r):
                    continue
                v = {}
                for i, f in fields.items():
                    if i < len(r):
                        val = r[i].strip()
                        if f in ('trait', 'qtl_name', 'chromosome', 'environment', 'method') and not val:
                            val = fill.get(f, '')
                        if val:
                            fill[f] = val if f in ('trait', 'environment', 'method') else fill.get(f, val)
                            if f in ('trait', 'qtl_name', 'chromosome'):
                                fill[f] = val
                        v[f] = val
                c = chrom(v.get('chromosome'))
                if not c:
                    continue
                start = end = peak = None
                cm = None
                if v.get('bp_interval') or v.get('cm_interval'):
                    hdr = header[[i for i, f in fields.items() if f in ('bp_interval', 'cm_interval')][0]]
                    a, b, cmi = interval(v.get('bp_interval') or v.get('cm_interval'), hdr)
                    start, end, cm = a, b, cmi
                if v.get('start') and v.get('end'):
                    hs = header[[i for i, f in fields.items() if f == 'start'][0]]
                    start, end = to_bp(v['start'], hs), to_bp(v['end'], hs)
                if v.get('position'):
                    hp = header[[i for i, f in fields.items() if f == 'position'][0]]
                    if re.search(r'[-–]|\.\.', v['position']) and not re.match(r'^-?\d', v['position'].strip()[1:2] or 'x'):
                        a, b, cmi = interval(v['position'], hp)
                        start, end = start or a, end or b
                    else:
                        peak = to_bp(v['position'], hp)
                markers = [x for x in re.split(r'[;,/ ]+|\s-\s|–', ' '.join(v.get(f, '') for f in ('marker', 'marker_left', 'marker_right'))) if re.search(r'[A-Za-z].*\d|\d.*[A-Za-z]', x)]
                placed = [marker_pos(x) for x in markers]
                placed = [p for p in placed if p and p[0] == c]
                a4s = a4e = a4p = None
                how = 'not placed'
                if placed:
                    ps = sorted(p[1] for p in placed)
                    if ps[-1] - ps[0] <= 30_000_000:
                        a4s, a4e = ps[0], ps[-1]
                        a4p = ps[0] if len(ps) == 1 else None
                        how = 'marker on a4'
                if a4s is None and (start or peak):
                    s0, e0 = (start, end) if start else (peak, peak)
                    if asm == 'a4':
                        a4s, a4e, how = s0, e0, 'published on a4'
                    elif asm == 'a2':
                        x1, x2, flg = a2lift.lift_interval(c, s0, e0)
                        if x1:
                            a4s, a4e, how = x1, x2, 'lifted Wm82.a2 -> a4'
                    elif asm == 'a1' and a1lift is not None:
                        x1, x2, flg = a1lift.lift_interval(c, s0, e0)
                        if x1:
                            a4s, a4e, how = x1, x2, 'lifted Wm82.a1 -> a4'
                    elif asm == 'ZH13':
                        x1, x2, flg = zh.lift_interval(c, s0, e0)
                        if x1:
                            a4s, a4e, how = x1, x2, 'lifted ZH13 gnm2 -> a4 (version assumed)'
                    if peak and a4s and a4s == a4e:
                        a4p = a4s
                trait_raw = v.get('trait') or cap_trait
                tr, cat = classify(trait_raw)
                p = fnum(v.get('p_value'))
                lp = fnum(v.get('neglog10p'))
                if p is None and lp is not None and 0 < lp < 400:
                    p = 10 ** (-lp)
                recs.append({
                    'source': 'Literature (auto)', 'record_type': rtype, 'locus_name': v.get('qtl_name') or (markers[0] if markers else ''),
                    'trait': tr, 'trait_category': cat, 'trait_original': trait_raw, 'chromosome': c if a4s else '',
                    'start_bp': a4s or '', 'end_bp': a4e or '', 'peak_bp': a4p or '', 'placement': how,
                    'published_chromosome': c, 'published_start': start or '', 'published_end': end or '',
                    'published_peak': peak or '', 'published_assembly': asm or 'not stated',
                    'start_cM': cm[0] if cm else '', 'end_cM': cm[1] if cm else '', 'peak_cM': fnum(v.get('peak_cm')) or '',
                    'lod': fnum(v.get('lod')) or '', 'p_value': p if p is not None else '', 'pve': fnum(v.get('pve')) or '',
                    'additive_effect': fnum(v.get('additive')) if v.get('additive') else '', 'markers': ';'.join(markers),
                    'environment': v.get('environment', ''), 'method': v.get('method') or ('GWAS' if rtype == 'GWAS' else ''),
                    'doi': doi, 'year': year, 'reference': ref, 'collection': pmc,
                    'source_url': f'https://europepmc.org/article/PMC/{pmc}',
                    'evidence_locator': f'{label or os.path.basename(path)}; row {k}', 'note': 'machine-extracted table row; check against source',
                })
                n_p += 1
        papers.append({'pmcid': pmc, 'doi': doi, 'year': year, 'assembly_detected': asm_paper or 'not stated', 'records': n_p,
                       'n_tables': sum(1 for t in tabs if t['pmcid'] == pmc), 'n_locus_tables': sum(1 for t in tabs if t['pmcid'] == pmc and t['locus_table'] == 'Y')})
    os.makedirs(OUT, exist_ok=True)
    for name, rows in (('literature_auto.csv', recs), ('literature_auto_tables.csv', tabs), ('literature_auto_papers.csv', papers)):
        if rows:
            with open(os.path.join(OUT, name), 'w', newline='') as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
                w.writeheader()
                w.writerows(rows)
    print(f'{len(papers)} papers, {sum(1 for t in tabs if t["locus_table"] == "Y")} locus tables of {len(tabs)}, {len(recs):,} records')
    print(Counter(r['placement'] for r in recs).most_common())
    print(Counter(p['assembly_detected'] for p in papers).most_common())


if __name__ == '__main__':
    main()
