# SoybeanQTLdb

[Open the database](https://lohanilab.github.io/soyQTLdb/) · [User guide](public/SoybeanQTLdb_User_Guide.docx) · [Report a correction](https://github.com/lohanilab/soyQTLdb/issues/new)

A curated, open reference of the mapped loci of soybean (*Glycine max*): QTL,
GWAS associations, meta-QTL and cloned genes, all placed on one genome —
Williams 82 (Wm82.a4) — with the assembly and coordinates each was published
on kept alongside.

It is a static site: CSV data, no server and no database engine, so it can be
hosted free on GitHub Pages, cloned, run offline, or read straight out of
`public/data/` with R, Python or a spreadsheet.

Part of **PlantQTLome** on [PGDD 2.0](https://chibba.agtec.uga.edu), which the
site links into for synteny, gene duplication and the collinear block around a
locus in other legumes.

## What is in it

| Resource | Coverage |
| --- | --- |
| QTL and GWAS records | 16,661 (7,674 QTL and 8,987 GWAS associations) |
| Publications screened or linked to records | 1,888 |
| Meta-QTL | 457 |
| QTL hotspots | 49 |
| Cloned genes | 269 |
| Genetic maps | 26, with 8,685 marker positions |
| Trait categories | 16, from yield and seed composition to nematode resistance |
| Years covered | 1990–2026 |
| Reference assembly | Williams 82 Wm82.a4 |

Records come from, in order of size: machine-read literature tables (5,461),
SoyBase and the LegumeInfo datastore (5,455), SSBP (4,190), SoyOmics (1,069),
hand-curated literature (375) and the inputs of published meta-QTL analyses
(111). Every record keeps its source, its reference and the assembly it was
published on; coordinates from Wm82.a1, a2 and ZH13 are converted to Wm82.a4
through whole-genome alignments, and a position that cannot be carried across
is reported as unresolved rather than forced.

## The pages

- **Search** — free text plus filters: trait, chromosome, record type, PVE
  range. A region (`Gm18:1.5-1.8 Mb`) or a Glyma gene id finds the records
  whose interval covers it. Every search is a URL you can share.
- **Genome map** — Circos and ideogram views of where loci sit.
- **Manhattan plot** — every GWAS association, with a movable significance
  threshold.
- **Hotspots and meta-QTL** — where independent studies agree.
- **Gene expression** — the soybean expression atlas, used to rank candidate
  genes inside an interval.
- **Synteny and pangenome** — the same locus in common bean, cowpea, peanut and
  the other legumes PGDD 2.0 holds.
- **Assembly conversion** — a position on one assembly, given on the others.
- **Tutorial** — annotated screenshots of each page and four worked examples,
  also available as a Word guide.

## The data

Everything the site draws is in [`public/data/`](public/data), as plain CSV or
JSON:

| File | What it holds |
| --- | --- |
| `qtl.csv` | every QTL and GWAS record, all columns |
| `metaqtl.csv` | published meta-QTL, intervals and source references |
| `hotspots.csv`, `hotspot_windows.csv` | hotspots and the windows tested |
| `cloned_genes.csv` | soybean genes whose function is established |
| `candidate_genes.csv`, `putative_candidates.*` | reported candidates and computationally ranked genes, respectively |
| `maps.csv`, `map_loci.csv` | genetic maps and their markers |
| `publications.csv` | papers linked to records and the screened literature catalogue |
| `gene_expression_atlas.csv.gz`, `expression/` | expression by tissue |

The Downloads page offers the same files, and any search exports exactly the
rows it matched.

## Running it locally

```sh
npm ci
npm run dev        # http://localhost:5173
npm run build      # static site in dist/
```

The build also runs `scripts/plot_statistics.R` to produce the companion
statistics report; install the R packages `plotly` and `htmltools` for a
production build, or skip it for development. GitHub Actions installs them and
regenerates the report on each deployment. Both views use the map parser to classify positions.

## Rebuilding the data

The [soybean rebuild script](scripts/soy/rebuild_all.sh) lists the steps in dependency order. It requires raw source files, alignment files, a Python environment and external cloned-gene curation scripts. These are separate from the website build. Use the bundled tables to run the site locally.

For a prepared curation environment, run the following from the repository root.

```sh
bash scripts/soy/rebuild_all.sh
```

Literature mining (Europe PMC search, full-text fetch, table extraction) is in
[scripts/soy](scripts/soy). The papers and journal supplements it downloads are **not**
kept in this repository: they are re-fetchable with the scripts, and are not
ours to redistribute.

## Deployment

1. In **Settings → Pages**, set **Source** = **GitHub Actions**.
2. Push to `main`. [`.github/workflows/deploy.yml`](.github/workflows/deploy.yml)
   builds the site and publishes it.

The workflow sets `VITE_BASE` to `/<repo-name>/` so asset paths and the router
work under a project-page sub-path, and copies `dist/index.html` to
`dist/404.html` so deep links survive a refresh. Put a domain in `public/CNAME`
to serve from `/` instead.

## Citing

Cite the original publication of any locus you use — it is on every record.

For the resource itself: Sharma A, Lohani N. *SoybeanQTLdb: the mapped loci of
soybean on one genome.* Manuscript in preparation.

Sources: SoyBase (USDA-ARS) via the LegumeInfo datastore, SoyOmics, SSBP, and
the publications listed on the Publications page. PGDD 2.0 for synteny and gene
duplication.

## Licence

MIT for the code. The curated data are released for research use; the
underlying records belong to the studies cited.
