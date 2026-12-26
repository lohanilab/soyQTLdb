"""public/data/downloads.json (rows and size of every downloadable table) for the Downloads page."""
import csv, gzip, json, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[2]
D = ROOT / 'public/data'
FILES = [
    ('QTL and GWAS', 'qtl.csv', 'QTL and GWAS associations', 'Every QTL and GWAS record: trait category, trait as published, population, method, Wm82.a4 chromosome and interval, markers, LOD, PVE, effect, placement method, published position, source collection and reference.'),
    ('QTL and GWAS', 'metaqtl.csv', 'Meta-QTL', 'Published meta-QTL with their Consensus 4.0 interval projected to Wm82.a4.'),
    ('QTL and GWAS', 'multitrait_within_study.csv', 'Multi-trait loci within studies', 'Loci one study reported for traits in two or more categories at the same markers or position.'),
    ('Analyses', 'putative_candidates.csv.gz', 'Putative candidate genes by position', 'Top-ranked genes (score >= 2 of 4: expression in trait tissues, tissue preference, annotation, reported candidate) inside every QTL and meta-QTL interval. Computed, not reported by the studies.'),
    ('Analyses', 'hotspots.csv', 'QTL hotspots', 'Regions where more independent studies map QTL than chance (1-Mb windows, permutation test, q < 0.01), with traits and genes.'),
    ('Analyses', 'hotspot_windows.csv', 'Study support per 1-Mb window', 'Independent studies, records and traits in every 1-Mb window of Wm82.a4, with the permutation q-value.'),
    ('Analyses', 'homoeolog_blocks.json', 'WGD paralogous blocks', 'Soybean self-synteny blocks from PGDD 2.0 (JSON rows: chr1, start1, end1, chr2, start2, end2, anchor pairs, orientation, median Ks, WGD event 1 = Glycine, 2 = early legume, 0 = older).'),
    ('Analyses', 'pgdd_qtl_index.tsv.gz', 'Genes inside QTL (PGDD index)', 'One row per Wm82.a4 gene x overlapping record (intervals up to 5 Mb), keyed by PGDD 2.0 gene id; the table PGDD locus pages use.'),
    ('Genes and markers', 'candidate_genes.csv', 'Reported candidate genes', 'Wm82.a4 genes named as candidates by the studies, with trait and record.'),
    ('Genes and markers', 'maps.csv', 'Genetic maps', 'SoyBase genetic maps used to place QTL by cM interpolation.'),
    ('Gene expression', 'gene_expression_atlas.csv.gz', 'Gene expression atlas', 'Mean TPM of Wm82.a4 genes in 29 tissues (Sreedasyam et al. 2023, Nucleic Acids Research), with position, tau, peak tissue group and seed-preferential call. Gzip-compressed CSV.'),
    ('Pedigree', 'pedigree_lines.csv', 'Pedigree lines', 'Every line in the US soybean pedigree with its parents, how the parents were established, which was the female, release year, maturity group, generation depth, descendants, founder composition and the alternative spellings merged into it.'),
    ('Pedigree', 'pedigree_edges.csv', 'Parent links', 'One row per parent link: line, parent, which parent, and the source the link came from.'),
    ('Pedigree', 'pedigree_founders.csv', 'Founders', 'Lines with no recorded parent, with how many lines carry them and how much of each they account for.'),
    ('Pedigree', 'pedigree_contrib.csv', 'Founder composition per line', "Each line's top founders and the share of its genome they account for, by the halving rule."),
    ('Pedigree', 'pedigree_decades.csv', 'Founder composition by decade', 'Average founder composition of the genotyped lines released in each decade.'),
    ('Pedigree', 'pedigree_aliases.csv', 'Line name spellings', 'Alternative spellings and synonyms, and the line each resolves to.'),
    ('Sources', 'publications.csv', 'Source publications', 'Every study behind the records, plus the screened catalogue of soybean mapping papers.'),
]
out = []
for group, name, title, desc in FILES:
    p = D / name
    if not p.exists():
        continue
    if name.endswith('.json'):
        rows, cols = len(json.loads(p.read_text())), 10
    else:
        op = gzip.open if name.endswith('.gz') else open
        with op(p, 'rt', newline='', encoding='utf-8') as fh:
            r = csv.reader(fh, delimiter='\t' if '.tsv' in name else ',')
            cols = len(next(r))
            rows = sum(1 for _ in r)
    out.append({'group': group, 'title': title, 'path': name, 'description': desc, 'rows': rows, 'columns': cols, 'bytes': p.stat().st_size})
(D / 'downloads.json').write_text(json.dumps({'files': out}, indent=1))
print(f'{len(out)} files -> public/data/downloads.json')
