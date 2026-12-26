"""Lift positions from an older soybean assembly to Wm82.a4 with the per-chromosome minimap2 alignments
written by scripts/liftover_align.sh (PAF with CIGAR in the cg tag).

A position is lifted only when it falls inside an aligned block (match/mismatch run) of an alignment of
the same chromosome; positions in gaps are moved to the nearest aligned base within MAX_GAP bp, and
otherwise return None. Published coordinates are never overwritten: callers keep them and add the lifted
values in separate columns.
"""
import bisect
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
LIFT_DIR = os.path.join(HERE, '..', '..', 'data', 'liftover')
MAX_GAP = 50_000
CIG = re.compile(r'(\d+)([MIDNSHP=X])')


class Liftover:
    def __init__(self, label):
        self.label = label
        self.blocks = {}  # chrom -> sorted list of (q_start, q_end, t_start, strand, aln_len)
        for i in range(1, 21):
            chrom = f'Gm{i:02d}'
            path = os.path.join(LIFT_DIR, f'{label}.{chrom}.paf')
            if not os.path.exists(path):
                continue
            bl = []
            for line in open(path):
                f = line.rstrip('\n').split('\t')
                qs, qe, strand, ts, te = int(f[2]), int(f[3]), f[4], int(f[7]), int(f[8])
                alen = int(f[10])
                cg = next((x[5:] for x in f[12:] if x.startswith('cg:Z:')), None)
                if cg is None:
                    continue
                # walk the CIGAR (target is the reference, query is the old assembly)
                q = qs if strand == '+' else qe
                t = ts
                for n, op in CIG.findall(cg):
                    n = int(n)
                    if op in 'M=X':
                        if strand == '+':
                            bl.append((q, q + n, t, '+', alen))
                            q += n
                        else:
                            bl.append((q - n, q, t, '-', alen))
                            q -= n
                        t += n
                    elif op == 'I':  # in query only
                        q = q + n if strand == '+' else q - n
                    elif op in 'DN':  # in target only
                        t += n
            bl.sort()
            self.blocks[chrom] = (bl, [b[0] for b in bl])

    def lift(self, chrom, pos):
        """0/1-based agnostic: returns the Wm82.a4 position on the same chromosome, or None."""
        if chrom not in self.blocks or pos is None:
            return None
        bl, starts = self.blocks[chrom]
        i = bisect.bisect_right(starts, pos) - 1
        best = None
        # several alignments may overlap; prefer the longest alignment containing the position
        for j in range(max(0, i - 40), min(len(bl), i + 2)):
            qs, qe, ts, strand, alen = bl[j]
            if qs <= pos < qe and (best is None or alen > best[4]):
                best = bl[j]
        if best:
            qs, qe, ts, strand, alen = best
            return ts + (pos - qs) if strand == '+' else ts + (qe - 1 - pos)
        # in a gap: nearest aligned base
        cands = []
        for j in (i, i + 1):
            if 0 <= j < len(bl):
                qs, qe, ts, strand, alen = bl[j]
                d = pos - (qe - 1) if pos >= qe else qs - pos
                edge = qe - 1 if pos >= qe else qs
                cands.append((d, alen, bl[j], edge))
        if not cands:
            return None
        d, _, b, edge = min(cands, key=lambda c: (c[0], -c[1]))
        if d > MAX_GAP:
            return None
        qs, qe, ts, strand, alen = b
        return ts + (edge - qs) if strand == '+' else ts + (qe - 1 - edge)

    def lift_interval(self, chrom, start, end):
        """Lift both ends; returns (start, end, flag). flag is '' when clean."""
        a = self.lift(chrom, start)
        b = self.lift(chrom, end) if end is not None and end != start else a
        if a is None or b is None:
            return None, None, 'end not alignable'
        lo, hi = min(a, b), max(a, b)
        flag = ''
        if end is not None and start is not None and end > start:
            ratio = (hi - lo + 1) / (end - start + 1)
            if ratio > 3 or ratio < 1 / 3:
                flag = f'interval size changed x{ratio:.2f} on lifting'
        return lo, hi, flag
