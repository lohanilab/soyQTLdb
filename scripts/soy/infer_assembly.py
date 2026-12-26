"""Which soybean assembly does each paper report its coordinates on?

Most papers that give base-pair positions never name the assembly in a table, so machine-extracted rows cannot
be lifted to Wm82.a4. This reads each paper's full text and records the assembly it names, with the sentence
it was found in, so the inference can be checked. Evidence, strongest first:

  explicit   Wm82.a1 / a2 / a4, Wm82.gnm1/2/4, Glyma1.0/1.1, Gmax_109/189/275/508 (Phytozome releases),
             Glycine_max_v2.0/v4.0, "assembly version 2", ZH13 / Zhonghuang 13, Gmax_ZH13
  gene ids   Glyma.01G123400 (a2 and later style) vs Glyma01g01234 (a1 style) in the text: the a1 style
             rules out a2/a4, the dotted style rules out a1
  genome paper cited: Schmutz 2010 (a1) or Valliyodan 2019 / Phytozome a4

A paper is assigned an assembly only when the explicit evidence is unambiguous (one assembly named, or one
named far more often than the others). Gene-ID style alone only narrows a1 vs later, and is reported as
a1_style / dotted_style, not as an assembly.

Writes data/literature/paper_assembly.tsv: pmcid, doi, assembly, basis, n_a1, n_a2, n_a4, n_zh13, evidence.
"""
import csv, json, os, re, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
L = ROOT / 'data/literature'
PAPERS = L / 'papers'

PAT = {
    'a1': re.compile(r'Wm82\.?a1(?:\.v1)?\b|Wm82\.gnm1\b|Glyma1\.[01]\b|Gmax_(?:109|189)\b|Glycine[_ ]max[_ ]v?1\.[01]\b|assembly\s+version\s+1\b|Glyma1\.01\b', re.I),
    'a2': re.compile(r'Wm82\.?a2(?:\.v1)?\b|Wm82\.gnm2\b|Gmax_275\b|Glycine[_ ]max[_ ]v?2\.0\b|Wm82\.a2\.v1\b|assembly\s+version\s+2\b|Gmax2\.0\b', re.I),
    'a4': re.compile(r'Wm82\.?a4(?:\.v1)?\b|Wm82\.gnm4\b|Gmax_508\b|Glycine[_ ]max[_ ]v?4\.0\b|assembly\s+version\s+4\b|Gmax4\.0\b', re.I),
    'zh13': re.compile(r'Zhonghuang\s*13|\bZH13\b|Gmax_ZH13|glyma\.Zh13', re.I),
    'a5': re.compile(r'Wm82\.?a5(?:\.v1)?\b|Wm82\.gnm5\b|Wm82\.NJAU|Gmax_NJAU', re.I),
}
A1_ID = re.compile(r'\bGlyma\d{2}g\d{5}\b')          # Glyma01g01234  (assembly 1 identifiers)
DOT_ID = re.compile(r'\bGlyma\.\d{2}G\d{6}\b')        # Glyma.01G012340 (assembly 2 and later)
TAG = re.compile(r'<[^>]+>')


def text_of(p):
    f = p / 'fulltext.xml'
    if not f.exists():
        return ''
    try:
        return TAG.sub(' ', f.read_text(errors='replace'))
    except Exception:
        return ''


def sentence(txt, m):
    a = max(0, txt.rfind('.', 0, m.start() - 1) + 1)
    b = txt.find('.', m.end())
    return re.sub(r'\s+', ' ', txt[a:b if b > 0 else m.end() + 80]).strip()[:300]


doi_of = {}
for name in ('candidates.tsv', 'epmc_all.tsv'):
    f = L / name
    if f.exists():
        for r in csv.DictReader(open(f), delimiter='\t'):
            k = (r.get('pmcid') or '').strip()
            if k:
                doi_of.setdefault(k, (r.get('doi') or '').strip())

rows = []
for p in sorted(PAPERS.iterdir()):
    if not p.is_dir():
        continue
    txt = text_of(p)
    if not txt:
        rows.append(dict(pmcid=p.name, doi=doi_of.get(p.name, ''), assembly='', basis='no full text',
                         n_a1=0, n_a2=0, n_a4=0, n_zh13=0, n_a5=0, id_style='', evidence=''))
        continue
    hits = {k: list(v.finditer(txt)) for k, v in PAT.items()}
    n = {k: len(v) for k, v in hits.items()}
    style = 'a1_style' if A1_ID.search(txt) and not DOT_ID.search(txt) else 'dotted_style' if DOT_ID.search(txt) else ''
    named = [k for k, v in n.items() if v]
    asm, basis, ev = '', '', ''
    if named:
        best = max(named, key=lambda k: n[k])
        rest = max([n[k] for k in named if k != best], default=0)
        if len(named) == 1 or n[best] >= 2 * rest + 1:
            asm, basis = best, 'named in the text'
            ev = sentence(txt, hits[best][0])
        else:
            basis = 'more than one assembly named: ' + ', '.join(f'{k}x{n[k]}' for k in named)
            ev = sentence(txt, hits[best][0])
    elif style == 'a1_style':
        asm, basis = 'a1', 'assembly-1 gene identifiers (Glyma01g01234) and no other assembly named'
        ev = sentence(txt, A1_ID.search(txt))
    else:
        basis = 'no assembly named'
    rows.append(dict(pmcid=p.name, doi=doi_of.get(p.name, ''), assembly=asm, basis=basis,
                     n_a1=n['a1'], n_a2=n['a2'], n_a4=n['a4'], n_zh13=n['zh13'], n_a5=n['a5'],
                     id_style=style, evidence=ev))

out = L / 'paper_assembly.tsv'
with open(out, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)
from collections import Counter
print(f'{len(rows)} papers')
print('assembly:', Counter(r['assembly'] or '(none)' for r in rows).most_common())
print('basis   :', Counter(r['basis'].split(':')[0] for r in rows).most_common())
print('id style:', Counter(r['id_style'] or '(none)' for r in rows).most_common())
