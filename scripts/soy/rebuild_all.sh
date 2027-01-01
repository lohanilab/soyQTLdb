#!/usr/bin/env bash
# Rebuild every SoybeanQTLdb data file, in dependency order. Run from anywhere.
set -euo pipefail
cd "$(dirname "$0")/../.."
PY=.venv/bin/python
$PY scripts/soy/build_ssbp.py || true
$PY scripts/soy/build_records.py            # curated loci.csv (needs data/liftover/*.paf)
$PY scripts/soy/export_site.py              # qtl.csv, metaqtl.csv, publications, PGDD index
$PY scripts/soy/load_new_harvest.py         # records mined later (data/curated/new_harvest)
[ -f public/data/expression/meta.json ] || $PY scripts/soy/build_expression.py
$PY scripts/soy/expression_csv.py
$PY scripts/soy/build_paralog_blocks.py
$PY scripts/soy/build_map_loci.py
$PY scripts/soy/build_liftover_chains.py
$PY scripts/soy/build_candidate_index.py
$PY scripts/soy/build_interval_counts.py
$PY scripts/soy/build_putative_candidates.py
$PY scripts/soy/build_hotspots.py
$PY scripts/soy/build_downloads_manifest.py
echo REBUILD DONE
# Cloned genes (LIS curated gene functions) and the mapped loci that contain them
$PY ~/Documents/projects/PlantQTLome_shared/gene_functions/build_cloned_genes.py glyma data/raw/annotation/glyma.Wm82.gnm4.ann1.T8TQ.gene_models_main.bed.gz data/curated/cloned_genes.csv
python3 ~/Documents/projects/PlantQTLome_shared/gene_functions/export_cloned_genes.py . gm
