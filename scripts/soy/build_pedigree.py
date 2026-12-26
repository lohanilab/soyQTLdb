"""Turn the US soybean pedigree workbook into the tables the site reads.

Input   data/raw/pedigree/Supplementary_tables_032025.xlsx
        S1 cultivar, parent1, parent2 (13,686 rows)   S2 line labels   S3 terminal-node matrix
        Genotyped_collection (year, maturity group, offspring counts)   Founder_lines

What it does beyond copying the sheet:

* Resolves parents that the sheet leaves blank, wherever the line's own name says who they are.
  Soybean line names carry their cross: "(Amsoy x Beeson)", "((Amsoy x Beeson) x Williams)",
  "Rps1kBC4ofPioneer9273", "Lincoln(2)". Each resolution is recorded with how it was made, and
  nothing is invented: a name that does not state its parents stays unresolved.
* Normalises the name spellings that keep the same line apart ("Wells II" / "WellsII",
  "Lincoln(2)" / "Lincoln"), so an orphan that is really a known cultivar joins it.
* Walks the graph: generation depth, descendant counts, and each line's founder composition by
  the usual halving rule, which gives the coefficient of parentage between any two lines.

Outputs (public/data/): pedigree_lines.csv, pedigree_edges.csv, pedigree_founders.csv,
pedigree_contrib.csv, pedigree_summary.json.
"""
import csv, json, re, sys
from collections import Counter, defaultdict, deque
from pathlib import Path

import openpyxl

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / 'data/raw/pedigree/Supplementary_tables_032025.xlsx'
OUT = ROOT / 'public/data'
CUR = ROOT / 'data/curated'

BLANK = {'', 'na', 'none', 'nan', 'unknown', '-', '?', 'null'}


def blank(v) -> bool:
    return v is None or str(v).strip().lower() in BLANK


def clean(v) -> str:
    return re.sub(r'\s+', ' ', str(v)).strip() if v is not None else ''


# ---------------------------------------------------------------- name handling
SEL_TAIL = re.compile(r'\((?:\d+|\?+)\)\s*$')


def tidy(name: str) -> str:
    """Repair the spellings the compilation carries: stray brackets, doubled separators."""
    s = re.sub(r'\s+', ' ', str(name)).strip().strip(',;')
    while s and not balanced(s):                 # "(Pioneer92B12(2)" and friends
        s2 = re.sub(r'^[\(\[]', '', s)
        s2 = re.sub(r'[\)\]]$', '', s2) if balanced(s2) is False else s2
        if s2 == s:
            s = s.replace('(', '', 1) if '(' in s else s.replace(')', '', 1)
        else:
            s = s2
        s = s.strip()
    s = re.sub(r'-{2,}', '-', s)
    return s.strip()


def key(name: str) -> str:
    """Spelling-insensitive identity of a line: case, punctuation and a selection tag ignored."""
    s = tidy(name).lower()
    while SEL_TAIL.search(s):                    # Harosoy(5), Williams(??) are the same line
        s = SEL_TAIL.sub('', s).strip()
    return re.sub(r'[^a-z0-9]', '', s)


def strip_sel(name: str):
    """"Lincoln(2)" -> ("Lincoln", True): a selection within a line."""
    s = tidy(name)
    return (SEL_TAIL.sub('', s).strip(), True) if SEL_TAIL.search(s) else (s, False)


def balanced(s: str) -> bool:
    d = 0
    for ch in s:
        if ch in '([':
            d += 1
        elif ch in ')]':
            d -= 1
            if d < 0:
                return False
    return d == 0


def split_cross(name: str):
    """Split a cross string into its two sides at the top-level ' x '. None if it is not one."""
    s = name.strip()
    while len(s) > 1 and s[0] in '([' and s[-1] in ')]' and balanced(s[1:-1]):
        s = s[1:-1].strip()
    depth, parts, last = 0, [], 0
    i = 0
    while i < len(s):
        ch = s[i]
        if ch in '([':
            depth += 1
        elif ch in ')]':
            depth -= 1
        elif depth == 0 and s[i:i + 3].lower() in (' x ', ' × '):
            parts.append(s[last:i].strip())
            last = i + 3
            i += 2
        i += 1
    parts.append(s[last:].strip())
    parts = [p for p in parts if p]
    if len(parts) == 2 and all(parts):
        return parts[0], parts[1]
    if len(parts) > 2:          # "A x B x C" reads left to right: ((A x B) x C)
        return ' x '.join(parts[:-1]), parts[-1]
    return None


BC = re.compile(r'^(?:[A-Za-z0-9]+)?BC\d*(?:F\d+)?of(.+)$', re.I)


def from_backcross(name: str):
    """"Rps1kBC4ofPioneer9273" -> the recurrent parent."""
    m = BC.match(name.strip())
    return m.group(1).strip() if m else None


# ---------------------------------------------------------------- read the workbook
print('reading', SRC.name)
wb = openpyxl.load_workbook(SRC, read_only=True, data_only=True)


def sheet(name, header_row):
    ws = wb[name]
    rows = list(ws.iter_rows(min_row=header_row, values_only=True))
    head = [clean(h) for h in rows[0]]
    return [dict(zip(head, [clean(v) if not blank(v) else '' for v in r])) for r in rows[1:] if r and not blank(r[0])]


ped = sheet('TableS1_All_pedigree_table', 3)
labels = {clean(r['LineName']): r['Group'] for r in sheet('TableS2_Labels_for_all_lines', 3)}
geno = sheet('Genotyped_collection', 1)
founders_sheet = {clean(r['Founder']): r['Descendants/Offsprings'] for r in sheet('Founder_lines', 3)}
print(f'  {len(ped):,} pedigree rows, {len(labels):,} labels, {len(geno):,} genotyped lines, '
      f'{len(founders_sheet):,} founders')

# ---------------------------------------------------------------- one record per line
# Canonical display name per key: prefer the spelling used as a cultivar, then the longest.
spellings: dict[str, set] = defaultdict(set)      # key -> every spelling seen
rows_by_key: dict[str, list] = defaultdict(list)  # key -> parent pairs reported for it
conflict: dict[str, str] = {}
parents: dict[str, list[str]] = {}
origin: dict[str, str] = {}


def see(name: str):
    name = tidy(name)
    if not name:
        return ''
    k = key(name)
    if k:
        spellings[k].add(name)
    return k


for r in ped:
    k = see(clean(r['Cultivar']))
    if not k:
        continue
    ps = [see(clean(r.get(f'Parent{i}', ''))) for i in (1, 2)]
    rows_by_key[k].append([p for p in ps if p])

for r in geno:
    see(clean(r['Name']))
for n in labels:
    see(n)
for n in founders_sheet:
    see(n)


def nicest(options) -> str:
    """The spelling to show: no selection tag, no brackets, then the shortest."""
    return sorted(options, key=lambda s: (bool(SEL_TAIL.search(s)), any(c in s for c in '()[]'), len(s), s))[0]


names = {k: nicest(v) for k, v in spellings.items() if k}

for k, rows in rows_by_key.items():
    # a row may be the line's own selection ("Harosoy(5)" -> "Harosoy"), which says nothing new;
    # take the richest real parent pair and note any genuine disagreement.
    real = [sorted(set(p for p in ps if p != k)) for ps in rows]
    real = [ps for ps in real if ps]
    if not real:
        parents[k] = []
        origin[k] = 'selection of the same line'
        continue
    real.sort(key=lambda ps: -len(ps))
    parents[k] = real[0]
    others = [ps for ps in real[1:] if ps != real[0]]
    if others:
        conflict[k] = '; '.join(' x '.join(names.get(p, p) for p in ps) for ps in others[:2])
    origin[k] = 'reported' if len(real[0]) == 2 else 'reported (one parent)'

print(f'  {len(names):,} distinct lines after merging spellings; '
      f'{len(conflict):,} lines are given different parents in different rows')


# ---------------------------------------------------------------- second source: SoyBase parentage
# SoyBase's parentage tool lists which parent was the female, the synonyms that tie PI numbers to
# cultivar names, and lines the workbook never mentions. Harvested by fetch_soybase_parentage.py.
SB = ROOT / 'data/raw/pedigree/soybase_parentage.tsv'
female: dict[str, str] = {}
male: dict[str, str] = {}
note: dict[str, str] = {}
from_soybase = Counter()
disagree = {}

if SB.exists():
    sb = list(csv.DictReader(open(SB), delimiter='\t'))
    print(f'  {len(sb):,} rows from the SoyBase parentage tool')

    def val(v):
        v = clean(v)
        return '' if v in ('-', '?') else v.replace('_', ' ')

    for r in sb:
        ind = val(r['individual'])
        if not ind:
            continue
        k = see(ind)
        for syn in (val(r.get('synonyms', '')) or '').split(','):
            syn = syn.strip()
            if syn and key(syn) == k:
                spellings[k].add(syn)
        f, m = val(r.get('female_parent', '')), val(r.get('male_parent', ''))
        if val(r.get('notes', '')):
            note[k] = val(r['notes'])
        if not f and not m:
            continue
        fk, mk = (see(f) if f else ''), (see(m) if m else '')
        if fk:
            female[k] = fk
        if mk:
            male[k] = mk
        have = [x for x in parents.get(k, []) if x != k]
        theirs = [x for x in (fk, mk) if x and x != k]
        if not have and theirs:
            parents[k] = theirs
            origin[k] = 'SoyBase parentage'
            from_soybase['parents added'] += 1
        elif have and theirs and set(have) != set(theirs):
            disagree[k] = ' x '.join(theirs)
            from_soybase['parents differ between sources'] += 1
        elif not have and not theirs:
            pass
    names.update({k: nicest(v) for k, v in spellings.items() if k and k not in names})
    for how, n in from_soybase.most_common():
        print(f'  SoyBase: {n:,} lines where {how}')

# ---------------------------------------------------------------- resolve what the sheet leaves open
resolved = Counter()
queue = deque(names)
while queue:
    k = queue.popleft()
    if len(parents.get(k, [])) == 2:
        continue
    name = names[k]
    base, is_sel = strip_sel(name)
    got, how = None, None

    cross = split_cross(name)
    if cross:
        got, how = cross, 'parsed from the cross in the name'
    elif (bc := from_backcross(name)):
        got, how = (bc,), 'recurrent parent of a backcross'
    elif is_sel and key(base) != k:
        got, how = (base,), 'selection within a line'

    if not got:
        continue
    ks = []
    for p in got:
        pk = key(p)
        if pk not in names:
            names[pk] = p
            queue.append(pk)        # a parent named by a cross may itself be a cross
        ks.append(pk)
    have = parents.get(k, [])
    if ks != have:
        parents[k] = ks
        origin[k] = how
        resolved[how] += 1

for how, n in resolved.most_common():
    print(f'  resolved {n:,}: {how}')

# drop self-parents and any edge that would make a line its own ancestor: the compilation has a
# few of these ("Williams(??)" is given Williams82, which descends from Williams).
for k, ps in parents.items():
    parents[k] = [p for p in ps if p != k and p in names]

cycles = []


def ancestors(start, stop_at=None, limit=400_000):
    seen, q, n = set(), deque(parents.get(start, [])), 0
    while q and n < limit:
        a = q.popleft(); n += 1
        if a in seen:
            continue
        seen.add(a)
        if a == stop_at:
            return seen
        q.extend(parents.get(a, []))
    return seen


for k in list(parents):
    keep = []
    for p in parents[k]:
        if k in ancestors(p):
            cycles.append((names[k], names[p]))
            continue
        keep.append(p)
    if keep != parents[k]:
        parents[k] = keep
        origin[k] = (origin.get(k, '') + '; an impossible parent was dropped').lstrip('; ')
if cycles:
    print(f'  dropped {len(cycles)} edge(s) that made a line its own ancestor, e.g. '
          + ', '.join(f'{c} <- {pp}' for c, pp in cycles[:3]))

# ---------------------------------------------------------------- graph measures
children = defaultdict(list)
for k, ps in parents.items():
    for p in ps:
        children[p].append(k)

sys.setrecursionlimit(50_000)


def memo_depth():
    depth, state = {}, {}

    def go(k):
        if k in depth:
            return depth[k]
        if state.get(k) == 'open':      # a cycle in the notation: stop rather than recurse
            return 0
        state[k] = 'open'
        ps = [p for p in parents.get(k, []) if p in names]
        d = 0 if not ps else 1 + max(go(p) for p in ps)
        state[k] = 'done'
        depth[k] = d
        return d

    for k in list(names):
        go(k)
    return depth


depth = memo_depth()


def descendants(k):
    seen, q = set(), deque(children.get(k, []))
    while q:
        c = q.popleft()
        if c in seen:
            continue
        seen.add(c)
        q.extend(children.get(c, []))
    return seen


# founder composition: half from each parent, all of it from a line with no known parents
def founder_mix():
    mix, state = {}, {}

    def go(k):
        if k in mix:
            return mix[k]
        if state.get(k) == 'open':
            return {k: 1.0}
        state[k] = 'open'
        ps = [p for p in parents.get(k, []) if p in names]
        if not ps:
            out = {k: 1.0}
        else:
            share = 1.0 / len(ps)
            out = defaultdict(float)
            for p in ps:
                for f, v in go(p).items():
                    out[f] += v * share
            out = {f: v for f, v in out.items() if v >= 0.0005}
        state[k] = 'done'
        mix[k] = out
        return out

    for k in list(names):
        go(k)
    return mix


mix = founder_mix()
root_of = {k: ps for k, ps in parents.items()}
is_founder = {k for k in names if not [p for p in parents.get(k, []) if p in names]}
print(f'  {len(is_founder):,} lines have no known parent; deepest pedigree is {max(depth.values())} generations')

# ---------------------------------------------------------------- extras per line
meta = {}
for r in geno:
    k = key(clean(r['Name']))
    meta[k] = {
        'maturity_group': r.get('MG', ''), 'year': r.get('Year', ''), 'decade': r.get('Decade', ''),
        'genomic': r.get('Genomic', ''), 'snpchip': r.get('SnpChip', ''),
        'sample_id': r.get('SampleID', ''), 'group_geno': r.get('Group', ''),
    }

label_by_key = {}
for n, g in labels.items():
    label_by_key.setdefault(key(n), g)

# ---------------------------------------------------------------- write
OUT.mkdir(parents=True, exist_ok=True)
nkids = {k: len(descendants(k)) for k in names}

with open(OUT / 'pedigree_lines.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['line', 'parent1', 'parent2', 'parent_source', 'group', 'year', 'maturity_group',
                'decade', 'generations', 'n_descendants', 'n_children', 'genotyped', 'snp_chip',
                'top_founder', 'top_founder_share', 'female_parent', 'male_parent',
                'other_parents_reported', 'soybase_parents', 'note', 'spellings'])
    for k in sorted(names, key=lambda x: names[x].lower()):
        ps = [p for p in parents.get(k, []) if p in names]
        m = meta.get(k, {})
        top = max(mix.get(k, {}).items(), key=lambda kv: kv[1], default=(None, 0))
        w.writerow([
            names[k], names.get(ps[0], '') if ps else '', names.get(ps[1], '') if len(ps) > 1 else '',
            origin.get(k, 'none reported'), label_by_key.get(k, ''), m.get('year', ''),
            m.get('maturity_group', ''), m.get('decade', ''), depth.get(k, 0), nkids.get(k, 0),
            len(children.get(k, [])), 'Y' if m.get('genomic') == 'Y' else '',
            'Y' if m.get('snpchip') == 'Y' else '',
            names.get(top[0], '') if top[0] else '', f'{top[1]:.3f}' if top[0] else '',
            names.get(female.get(k, ''), ''), names.get(male.get(k, ''), ''),
            conflict.get(k, ''), disagree.get(k, ''), note.get(k, ''),
            ' | '.join(sorted(spellings[k])) if len(spellings[k]) > 1 else '',
        ])

with open(OUT / 'pedigree_aliases.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['spelling', 'line'])
    for k in sorted(names, key=lambda x: names[x].lower()):
        for sp in sorted(spellings[k]):
            if sp != names[k]:
                w.writerow([sp, names[k]])

with open(OUT / 'pedigree_edges.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['line', 'parent', 'role', 'source'])
    for k in sorted(names, key=lambda x: names[x].lower()):
        ps = [p for p in parents.get(k, []) if p in names]
        for i, p in enumerate(ps):
            w.writerow([names[k], names[p], f'parent{i + 1}', origin.get(k, '')])

with open(OUT / 'pedigree_founders.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['founder', 'n_descendants', 'mean_contribution', 'summed_contribution', 'lines_carrying'])
    carry = defaultdict(list)
    for k, m2 in mix.items():
        for f, v in m2.items():
            carry[f].append(v)
    rows = []
    for f, vs in carry.items():
        rows.append((names.get(f, f), nkids.get(f, 0), sum(vs) / len(vs), sum(vs), len(vs)))
    for r in sorted(rows, key=lambda r: -r[3]):
        w.writerow([r[0], r[1], f'{r[2]:.4f}', f'{r[3]:.1f}', r[4]])

with open(OUT / 'pedigree_contrib.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['line', 'founder', 'contribution'])
    for k in sorted(names, key=lambda x: names[x].lower()):
        top = sorted(mix.get(k, {}).items(), key=lambda kv: -kv[1])[:8]
        for f, v in top:
            if v >= 0.01 and f != k:
                w.writerow([names[k], names.get(f, f), f'{v:.4f}'])

# ---------------------------------------------------------------- check against the authors' own lists
# Table S3 names every ancestor of 138 terminal lines. Walking our graph should recover them.
def check_terminal_nodes():
    ws = wb['TableS3_Terminal_Nodes']
    grid = [r for r in ws.iter_rows(min_row=3, values_only=True)]
    header = [clean(v) for v in grid[0]]
    out = []
    for col in range(1, len(header)):
        node = header[col]
        if not node:
            continue
        theirs = {key(clean(r[col])) for r in grid[2:] if col < len(r) and not blank(r[col])}
        theirs.discard('')
        k = key(node)
        if k not in names or not theirs:
            continue
        ours, q = set(), deque(parents.get(k, []))
        while q:
            a = q.popleft()
            if a in ours:
                continue
            ours.add(a)
            q.extend(parents.get(a, []))
        hit = len(theirs & ours)
        out.append((node, len(theirs), hit, len(ours)))
    return out


check = check_terminal_nodes()
if check:
    recall = sum(h for _, t, h, _ in check) / max(1, sum(t for _, t, _, _ in check))
    exact = sum(1 for _, t, h, _ in check if h == t)
    print(f'  checked against the authors\' own ancestor lists for {len(check)} lines: '
          f'{recall * 100:.1f}% of their ancestors recovered, {exact} lists matched in full')

# ---------------------------------------------------------------- how the base changed over time
# The genotyped collection carries release years, so the founder composition of the lines released in
# each decade can be averaged: this is the narrowing (or widening) of the base, decade by decade.
top_f = [f for f, _ in sorted(carry.items(), key=lambda kv: -sum(kv[1]))[:10]]
river = defaultdict(lambda: defaultdict(float))
river_n = Counter()
mg_by_decade = defaultdict(Counter)
for r in geno:
    k = key(clean(r['Name']))
    dec = r.get('Decade', '')
    if not dec or k not in names:
        continue
    river_n[dec] += 1
    mg_by_decade[dec][r.get('MG', '') or '?'] += 1
    m2 = mix.get(k, {})
    for f in top_f:
        river[dec][f] += m2.get(f, 0.0)
    river[dec]['other'] += max(0.0, sum(m2.values()) - sum(m2.get(f, 0) for f in top_f))

with open(OUT / 'pedigree_decades.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['decade', 'n_lines', 'founder', 'mean_share'])
    for dec in sorted(river):
        n = river_n[dec]
        for f in top_f + ['other']:
            v = river[dec].get(f, 0.0) / max(1, n)
            if v > 0:
                w.writerow([dec, n, names.get(f, f), f'{v:.4f}'])

# ---------------------------------------------------------------- compact graph for the browser
# The CSVs are the download; the page reads this instead, which is a fraction of the size: names once,
# parents as indices, and only the per-line fields the viewer shows.
order = sorted(names, key=lambda k: names[k].lower())
idx = {k: i for i, k in enumerate(order)}
GROUPS = ['', 'Cultivar', 'Founder', 'Orphan', 'Selection']
graph = {
    'names': [names[k] for k in order],
    'p1': [idx.get(parents.get(k, [None])[0], -1) if parents.get(k) else -1 for k in order],
    'p2': [idx[parents[k][1]] if len(parents.get(k, [])) > 1 and parents[k][1] in idx else -1 for k in order],
    'gen': [depth.get(k, 0) for k in order],
    'desc': [nkids.get(k, 0) for k in order],
    'group': [GROUPS.index(label_by_key.get(k, '')) if label_by_key.get(k, '') in GROUPS else 0 for k in order],
    'groups': GROUPS,
    'year': {str(idx[k]): meta[k]['year'] for k in order if meta.get(k, {}).get('year')},
    'mg': {str(idx[k]): meta[k]['maturity_group'] for k in order if meta.get(k, {}).get('maturity_group')},
    'geno': [idx[k] for k in order if meta.get(k, {}).get('genomic') == 'Y'],
    'chip': [idx[k] for k in order if meta.get(k, {}).get('snpchip') == 'Y'],
    'source': {str(idx[k]): origin[k] for k in order if origin.get(k) and origin[k] != 'reported'},
    'conflict': {str(idx[k]): conflict[k] for k in order if k in conflict},
    'female': {str(idx[k]): idx[female[k]] for k in order if female.get(k) in idx},
    'note': {str(idx[k]): note[k] for k in order if k in note},
    'disagree': {str(idx[k]): disagree[k] for k in order if k in disagree},
    'alias': {sp: idx[k] for k in order for sp in spellings[k] if sp != names[k]},
}
(OUT / 'pedigree_graph.json').write_text(json.dumps(graph, separators=(',', ':')))
print(f"  pedigree_graph.json {len(json.dumps(graph, separators=(',', ':'))) / 1024:.0f} KB "
      f"({len(order):,} lines)")

# summary
decades = Counter(m['decade'] for m in meta.values() if m.get('decade'))
groups = Counter(label_by_key.get(k, 'Unlabelled') for k in names)
summary = {
    'n_lines': len(names),
    'n_edges': sum(len([p for p in ps if p in names]) for ps in parents.values()),
    'n_rows_source': len(ped),
    'resolved': dict(resolved),
    'n_reported_both': sum(1 for k in names if origin.get(k) == 'reported'),
    'n_unresolved': sum(1 for k in names if k in is_founder and label_by_key.get(k) != 'Founder'),
    'n_founders_labelled': sum(1 for k in names if label_by_key.get(k) == 'Founder'),
    'max_generations': max(depth.values()),
    'mean_generations': round(sum(depth.values()) / len(depth), 2),
    'n_genotyped': sum(1 for m in meta.values() if m.get('genomic') == 'Y'),
    'groups': groups.most_common(),
    'decades': sorted(decades.items()),
    'top_founders': [
        {'founder': names.get(f, f), 'summed': round(sum(vs), 1), 'lines': len(vs),
         'mean': round(sum(vs) / len(vs), 4)}
        for f, vs in sorted(((f, vs) for f, vs in carry.items()), key=lambda kv: -sum(kv[1]))[:25]
    ],
    'check_terminal_nodes': {
        'n_lines': len(check),
        'recall': round(sum(h for _, t, h, _ in check) / max(1, sum(t for _, t, _, _ in check)), 4),
        'n_complete': sum(1 for _, t, h, _ in check if h == t),
        'worst': sorted(({'line': n, 'theirs': t, 'found': h} for n, t, h, _ in check),
                        key=lambda d: d['found'] - d['theirs'])[:5],
    },
    'river_founders': [names.get(f, f) for f in top_f],
    'genotyped_by_decade': [
        {'decade': d, 'n': river_n[d],
         'maturity_groups': sorted(((g, c) for g, c in mg_by_decade[d].items()), key=lambda gc: -gc[1])[:6]}
        for d in sorted(river_n)],
    'soybase': {'rows': len(female), 'parents_added': from_soybase['parents added'],
                'parents_differ': from_soybase['parents differ between sources'],
                'with_female_parent': len(female)},
    'n_conflicting_rows': len(conflict),
    'n_cycles_dropped': len(cycles),
    'n_aliases': sum(len(v) - 1 for v in spellings.values() if len(v) > 1),
    'source': 'Supplementary tables of the US soybean pedigree compilation (March 2025)',
}
(OUT / 'pedigree_summary.json').write_text(json.dumps(summary, indent=1))

print(f"wrote pedigree_lines.csv ({len(names):,}), pedigree_edges.csv ({summary['n_edges']:,}), "
      f"pedigree_founders.csv, pedigree_contrib.csv, pedigree_summary.json")
print(f"  reported both parents {summary['n_reported_both']:,} · "
      f"resolved {sum(resolved.values()):,} · still without a parent {len(is_founder):,}")
