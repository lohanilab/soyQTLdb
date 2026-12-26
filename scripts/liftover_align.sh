#!/usr/bin/env bash
# Align each chromosome of an older assembly to the same chromosome of Wm82.a4 (minimap2, CIGAR kept),
# so published coordinates can be lifted by walking the alignment. Runs at low priority.
set -euo pipefail
S="$(cd "$(dirname "$0")/.." && pwd)"; G=$S/data/raw/genomes; O=$S/data/liftover; mkdir -p $O/tmp
T=$G/glyma.Wm82.gnm4.4PTR.genome_main.fna.gz
align() { # $1 source fasta, $2 source chr prefix, $3 label, $4 preset
  for i in $(seq -w 1 20); do
    out=$O/$3.Gm$i.paf; [ -s $out ] && continue
    samtools faidx $1 "$2$i" > $O/tmp/q.fa
    samtools faidx $T "glyma.Wm82.gnm4.Gm$i" > $O/tmp/t.fa
    nice -n 15 minimap2 -t 4 -c -x $4 --secondary=no $O/tmp/t.fa $O/tmp/q.fa > $out.part 2>/dev/null && mv $out.part $out
    echo "$3 Gm$i $(wc -l < $out) alignments"
  done
}
align $G/glyma.Wm82.gnm1.FCtY.genome_main.fna.gz glyma.Wm82.gnm1.Gm  Wm82a1_to_a4 asm5
align $G/glyma.Wm82.gnm2.DTC4.genome_main.fna.gz glyma.Wm82.gnm2.Gm  Wm82a2_to_a4 asm5
align $G/glyma.Zh13.gnm2.LV9P.genome_main.fna.gz glyma.Zh13.gnm2.Chr ZH13v2_to_a4 asm10
rm -rf $O/tmp; echo ALL DONE
