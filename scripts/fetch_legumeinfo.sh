#!/usr/bin/env bash
# Download the open LegumeInfo / SoyBase datastore files SoybeanQTLdb is built from.
set -euo pipefail
B=https://data.legumeinfo.org/Glycine/max
R="$(cd "$(dirname "$0")/.." && pwd)/data/raw"
get() { [ -s "$2" ] || curl -sSfL --retry 3 -o "$2" "$1"; }
ls_dir() { curl -sSf "$1/" | grep -o 'href="[^"/]*"' | sed 's/href=//;s/"//g'; }
# genomes (main chromosomes)
for g in Wm82.gnm4.4PTR Wm82.gnm2.DTC4 Zh13.gnm1.N6C8 Zh13.gnm2.LV9P; do
  get "$B/genomes/$g/glyma.$g.genome_main.fna.gz" "$R/genomes/glyma.$g.genome_main.fna.gz"
done
# Wm82.a4 annotation
A=Wm82.gnm4.ann1.T8TQ
for f in gene_models_main.bed.gz gene_models_main.gff3.gz info_annot.txt.gz info_gene_annot.txt.gz info_synonyms.txt.gz MANIFEST; do
  [ "$f" = MANIFEST ] && continue
  get "$B/annotations/$A/glyma.$A.$f" "$R/annotation/glyma.$A.$f"
done
# Wm82.a2 annotation (gene correspondences for older candidate genes)
get "$B/annotations/Wm82.gnm2.ann1.RVB6/glyma.Wm82.gnm2.ann1.RVB6.gene_models_main.bed.gz" "$R/annotation/glyma.Wm82.gnm2.ann1.RVB6.gene_models_main.bed.gz" || true
# expression atlas on a4
E=Wm82.gnm4.ann1.expr.Wm82.Sreedasyam_Plott_2023
for f in values.tsv.gz samples.tsv.gz obo.tsv.gz; do get "$B/expression/$E/glyma.$E.$f" "$R/expression/glyma.$E.$f"; done
# markers on gnm4 and gnm2
for m in $(ls_dir "$B/markers" | grep -E '^Wm82\.gnm[24]\.mrk\.'; curl -sSf "$B/markers/" | grep -o 'href="Wm82.gnm[24].mrk[^"]*/"' | sed 's/href="//;s#/"##'); do
  for f in $(ls_dir "$B/markers/$m" | grep -E '\.gff3\.gz$|\.tsv\.gz$'); do mkdir -p "$R/legumeinfo/markers/$m"; get "$B/markers/$m/$f" "$R/legumeinfo/markers/$m/$f"; done
done
# QTL, GWAS, maps collections
for kind in qtl gwas maps; do
  for c in $(curl -sSf "$B/$kind/" | grep -o 'href="[^"/]*/"' | sed 's/href="//;s#/"##' | grep -v '^\.\.$'); do
    mkdir -p "$R/legumeinfo/$kind/$c"
    for f in $(ls_dir "$B/$kind/$c" | grep -E '\.tsv\.gz$|\.txt$|\.yml$'); do get "$B/$kind/$c/$f" "$R/legumeinfo/$kind/$c/$f"; done
  done
done
echo done
