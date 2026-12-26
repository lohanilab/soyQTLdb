"""Browser coordinate conversion tables (public/data/liftover/<from>__<to>.tsv + manifest.json), read by
src/lib/liftover.ts and the Convert page.

From the per-chromosome minimap2 alignments of scripts/liftover_align.sh (data/liftover/<pair>.<chr>.paf):
primary alignments, MAPQ >= 5, block >= 10 kb on both assemblies, same chromosome; overlapping blocks resolved
greedily, longest first, so blocks are disjoint on both assemblies. Rows: chromosome srcStart srcEnd dstStart dstEnd
(dstStart > dstEnd for a reversed block). Positions inside a block are placed proportionally; gaps are not converted.
Both directions are written from the same blocks.
"""
import json, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
L = ROOT / 'data/liftover'
OUT = ROOT / 'public/data/liftover'
OUT.mkdir(parents=True, exist_ok=True)
CHRS = [f'Gm{i:02d}' for i in range(1, 21)]
PAIRS = {'Wm82a1_to_a4': 'Wm82.a1', 'Wm82a2_to_a4': 'Wm82.a2', 'ZH13v2_to_a4': 'ZH13 v2'}
TARGET = 'Wm82.a4'
gm = lambda s: 'Gm%02d' % int(re.search(r'(\d+)$', s).group(1))


def blocks(paf, c):
    rows, qlen, tlen = [], 0, 0
    for line in open(paf):
        f = line.split('\t')
        if 'tp:A:P' not in line or int(f[11]) < 5 or gm(f[0]) != c or gm(f[5]) != c:
            continue
        qlen, tlen = int(f[1]), int(f[6])
        qs, qe, strand, ts, te = int(f[2]), int(f[3]), f[4], int(f[7]), int(f[8])
        if min(qe - qs, te - ts) >= 10_000:
            rows.append((qs, qe, strand, ts, te))
    rows.sort(key=lambda r: -(r[1] - r[0]))
    keep, qiv, tiv = [], [], []
    ov = lambda iv, a, b: any(a < y and x < b for x, y in iv)
    for r in rows:
        if ov(qiv, r[0], r[1]) or ov(tiv, r[3], r[4]):
            continue
        keep.append(r); qiv.append((r[0], r[1])); tiv.append((r[3], r[4]))
    return sorted(keep), qlen, tlen


manifest = {'pairs': [], 'method': 'minimap2 -x asm5 whole-chromosome alignment; primary, MAPQ >= 5, blocks >= 10 kb, disjoint', 'stats': {}}
for pair, src in PAIRS.items():
    fwd, rev, stat = [], [], {}
    for c in CHRS:
        b, ql, tl = blocks(L / f'{pair}.{c}.paf', c)
        for qs, qe, s, ts, te in b:
            d = (ts, te) if s == '+' else (te, ts)
            fwd.append((c, qs, qe, *d))
            rev.append((c, ts, te, qs, qe) if s == '+' else (c, ts, te, qe, qs))
        cq = sum(r[1] - r[0] for r in b) / ql if ql else 0
        ct = sum(r[4] - r[3] for r in b) / tl if tl else 0
        stat[c] = {'blocks': len(b), 'cov_src': round(cq, 4), 'cov_dst': round(ct, 4)}
    tag = src.replace(' ', '_')
    for rows, a, z in ((fwd, src, TARGET), (rev, TARGET, src)):
        fn = f'{a.replace(" ", "_")}__{z.replace(" ", "_")}.tsv'
        with open(OUT / fn, 'w') as fh:
            fh.write(f'# {a} -> {z}: chromosome srcStart srcEnd dstStart dstEnd\n')
            for r in sorted(rows, key=lambda r: (r[0], r[1])):
                fh.write('\t'.join(map(str, r)) + '\n')
        manifest['pairs'].append({'from': a, 'to': z, 'file': fn})
    manifest['stats'][src] = stat
    lo = min(min(s['cov_src'], s['cov_dst']) for s in stat.values())
    print(f'{src} -> {TARGET}: {len(fwd):,} blocks; lowest chromosome coverage {lo:.1%}')
(OUT / 'manifest.json').write_text(json.dumps(manifest, indent=1))
