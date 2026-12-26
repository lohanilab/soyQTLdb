/**
 * Screenshots for the user guide.
 *
 * Each section below is one annotated screenshot: the page to open, how to
 * prepare it, and the things to point at. For every callout the element's
 * position on the screenshot is recorded, so annotate.py can draw a numbered
 * arrow to it. The same list (titles, text, callouts) is written to
 * src/lib/guide.json, which the Tutorial page and the Word guide both read -
 * the site and the document cannot drift apart.
 *
 * Run through scripts/guide/build.sh (needs the built site served locally).
 */
const fs = require('fs')
const path = require('path')
const { chromium } = require('playwright-core')

const BASE = process.env.GUIDE_BASE || 'http://localhost:4873'
const RAW = process.env.GUIDE_RAW
const SCALE = 2
const W = 1400

// side: where the numbered badge sits relative to the element it points at
const SECTIONS = [
  {
    id: 'home', title: 'Home page', url: '/', height: 1040,
    intro: 'The home page is the starting point: search the whole database, see how much it holds, and jump straight to a task.',
    callouts: [
      { find: (p) => p.locator('nav[aria-label="Main"]').first(), side: 'right', label: 'Menu', text: 'The sidebar lists every page, grouped as Explore the genome (map, hotspots, Manhattan plot, genes and expression, synteny, pangenome, multi-trait loci), Data tables, Tools and Help. On a phone it opens from the menu button.' },
      { find: (p) => p.getByPlaceholder('Type a trait, gene, marker or region…'), side: 'bottom', label: 'Search box', text: 'Type a trait, QTL name, marker (Satt309), Glyma gene ID, a region such as Gm18:1.5-1.8 Mb, or an author, and press Search. The examples below it run a search in one click.' },
      { find: (p) => p.locator('section[aria-label="Database counts"]'), side: 'top', label: 'Live counts', text: 'QTL, GWAS associations, meta-QTL, hotspots, cloned genes and publications, computed from the current data each time the page loads. Click a number to open the matching records.' },
      { find: (p) => p.getByText('What would you like to do?'), side: 'left', label: 'Tasks', text: 'Shortcuts to the common tasks, each with a worked example: find QTL for a trait, look up a gene or region, rank candidate genes, see hotspots, browse the map, download the data.' },
    ],
  },
  {
    id: 'search', title: 'Search', url: '/search?trait=Seed%20oil%20and%20fatty%20acids&chromosome=Gm20', height: 1080,
    prep: async (p) => { await p.getByText('QTL records match').waitFor({ timeout: 90000 }); await p.evaluate(() => window.scrollTo(0, 235)) },
    intro: 'Search combines free text with filters. Filters narrow the table as you set them, and the web address changes with them, so a search can be bookmarked or shared.',
    callouts: [
      { find: (p) => p.getByPlaceholder(/^QTL, trait, marker, Glyma gene ID/), side: 'top', label: 'Free text', text: 'Matches QTL name, trait, parameter, marker, candidate gene, reference and population. A region (Gm18:1.5-1.8 Mb) or a Glyma gene ID finds the records whose Wm82.a4 interval covers it (next section).' },
      { find: (p) => p.locator('label', { hasText: 'Trait class' }).locator('select'), side: 'top', label: 'Trait class', text: 'A broad trait class (yield and seed, seed composition, biotic stress, abiotic stress, development and morphology, others). Choosing one limits the Trait list.' },
      { find: (p) => p.locator('label', { hasText: /^Trait/ }).filter({ hasNotText: 'class' }).locator('select').first(), side: 'left', label: 'Trait', text: 'One of the 16 trait categories, such as Seed oil and fatty acids or Nematode resistance.' },
      { find: (p) => p.locator('label', { hasText: 'Chromosome' }).locator('select'), side: 'bottom', label: 'Chromosome and record type', text: 'Limit the results to one chromosome, and to QTL or GWAS associations.' },
      { find: (p) => p.getByPlaceholder('min'), side: 'bottom', label: 'PVE range', text: 'Keep only records whose phenotypic variance explained falls between a minimum and a maximum (in %).' },
      { find: (p) => p.getByText('QTL records match'), side: 'right', label: 'Result count', text: 'How many records match, out of the whole database.' },
      { find: (p) => p.getByRole('button', { name: 'Export CSV' }), side: 'top', label: 'Export CSV', text: 'Downloads exactly the rows that match, with every column, for use in R, Python or Excel.' },
    ],
  },
  {
    id: 'search-locus', title: 'Search by region or gene', url: '/search?q=Gm18%3A1.5-1.8%20Mb', height: 980,
    prep: async (p) => { await p.getByText('Overlapping this region').waitFor({ timeout: 90000 }); await p.getByText('Overlapping this region').scrollIntoViewIfNeeded(); await p.evaluate(() => window.scrollBy(0, -330)) },
    intro: 'Type a physical region or a Glyma gene ID to see everything mapped there: the QTL, GWAS associations and meta-QTL whose Wm82.a4 intervals overlap, the genes in the region, any hotspot, and links to synteny in PGDD 2.0.',
    callouts: [
      { find: (p) => p.getByPlaceholder(/^QTL, trait, marker, Glyma gene ID/), side: 'top', label: 'Region or gene', text: 'Gm18:1.5-1.8, Gm18:1.5-1.8 Mb, a base-pair range or Glyma.18G022500. Only records placed on Wm82.a4 are matched.' },
      { find: (p) => p.getByText('Overlapping this region'), side: 'right', label: 'What is there', text: 'How many records and meta-QTL overlap the region (or contain the gene).' },
      { find: (p) => p.getByRole('link', { name: /Ranked genes/ }).first(), side: 'bottom', label: 'Genes in the region', text: 'Ranked genes opens the genes ranked by expression and annotation evidence; the grid button beside it opens their tissue-expression heatmap in place.' },
      { find: (p) => p.getByText(/In hotspots?:/).last(), side: 'right', label: 'Hotspots', text: 'Hotspots that overlap the region, with the number of independent studies behind each.' },
      { find: (p) => p.getByText('PGDD 2.0:').first(), side: 'right', label: 'PGDD 2.0', text: 'Synteny of soybean with wild soybean, common bean, cowpea, Medicago and peanut in PGDD 2.0 (Plant Genome Duplication Database), as dot plots or riparian plots.' },
    ],
  },
  {
    id: 'table', title: 'Working with a table', url: '/data/qtl', height: 900,
    prep: async (p) => { await p.getByRole('button', { name: 'Export CSV' }).waitFor({ timeout: 90000 }); await p.evaluate(() => window.scrollTo(0, 200)) },
    intro: 'Every table works the same way, whether it holds QTL, meta-QTL, candidate genes or publications.',
    callouts: [
      { find: (p) => p.getByPlaceholder(/^Filter these rows/), side: 'top', label: 'Filter the table', text: 'Filters the rows as you type. Every word must appear somewhere in the row, so “oil Gm20” keeps seed-oil records on chromosome Gm20.' },
      { find: (p) => p.getByRole('button', { name: 'Columns' }), side: 'top', label: 'Columns and link', text: 'Columns hides or shows columns (remembered in your browser); Link copies a link to this exact view.' },
      { find: (p) => p.getByRole('button', { name: 'Export CSV' }), side: 'top', label: 'Export CSV', text: 'Downloads the rows currently shown.' },
      { find: (p) => p.locator('thead th').nth(2), side: 'bottom', label: 'Sort and definitions', text: 'Click a column heading to sort by it; click again to reverse. Hover the small “?” for the definition of the column.' },
      { find: (p) => p.locator('button[aria-label^="Expression heatmap for"]').first(), side: 'bottom', label: 'Genes in the interval', text: 'For records with an interval on Wm82.a4: the number of genes inside opens them ranked by evidence; the grid button opens their expression heatmap.' },
    ],
  },
  {
    id: 'statistics', title: 'Statistics', url: '/statistics', height: 1060,
    prep: async (p) => { await p.getByText('QTL by trait').first().waitFor({ timeout: 90000 }); await p.evaluate(() => window.scrollTo(0, 250)) },
    intro: 'The Statistics page summarises what the database holds. All numbers are computed from the current data when the page opens.',
    callouts: [
      { find: (p) => p.locator('.card', { hasText: 'QTL and GWAS records' }).first(), side: 'top', label: 'Totals', text: 'Records, GWAS associations, meta-QTL and source publications.' },
      { find: (p) => p.locator('tr', { hasText: 'Biotic stress' }).first(), side: 'left', label: 'Trait classes', text: 'The six trait classes with their totals; the bar length is proportional to the number of records.' },
      { find: (p) => p.locator('tr', { hasText: 'Nematode resistance' }).first(), side: 'left', label: 'Trait categories', text: 'Each category with its count and its share of all records. The rows add up to the total.' },
    ],
  },
  {
    id: 'map-circos', title: 'Genome map: Circos view', url: '/map', height: 1500,
    prep: async (p) => { await p.getByText('Circos genome view').waitFor({ timeout: 120000 }); await p.evaluate(() => window.scrollTo(0, 290)); await p.waitForTimeout(1200) },
    intro: 'The Map page draws QTL and meta-QTL on the soybean genome. The Circos view shows the 20 chromosomes in a circle, with the blocks left by soybean’s two whole-genome duplications drawn as links in the centre.',
    callouts: [
      { find: (p) => p.getByText('Show QTLs'), side: 'top', label: 'Layers', text: 'Switch QTL and meta-QTL on or off.' },
      { find: (p) => p.getByRole('button', { name: 'Circos', exact: true }), side: 'top', label: 'Choose the view', text: 'Ideogram, Circos and Landscape show records by physical position on Wm82.a4.' },
      { find: (p) => p.getByRole('button', { name: 'PNG' }), side: 'top', label: 'Export', text: 'Save the current view as SVG, PNG or JPEG. PNG and JPEG are saved at print resolution.' },
      { find: (p) => p.getByRole('button', { name: 'Nematode resistance' }).first(), side: 'left', label: 'Highlight traits', text: 'Click one or several traits to show only those. The colours here are the colours used in the plot.' },
      { find: (p) => p.getByText('by WGD event').first(), side: 'top', label: 'Duplicated blocks', text: 'Links join paralogous blocks from PGDD 2.0, coloured by the duplication that made them: the Glycine WGD (about 13 million years ago, Ks < 0.3) or the early-legume WGD (about 59 million years ago). A QTL on both copies of a block is a candidate duplicated QTL.' },
    ],
  },
  {
    id: 'map-ideogram', title: 'Genome map: Ideogram view', url: '/map', height: 1250,
    prep: async (p) => { await p.getByText('Circos genome view').waitFor({ timeout: 120000 }); await p.getByRole('button', { name: 'Ideogram', exact: true }).click(); await p.waitForTimeout(2500); await p.evaluate(() => window.scrollTo(0, 620)); await p.waitForTimeout(800) },
    intro: 'The Ideogram view lays the chromosomes side by side, each at its true physical length on Wm82.a4.',
    callouts: [
      { find: (p) => p.locator('svg').filter({ has: p.locator('text', { hasText: 'Gm20' }) }).last(), side: 'left', label: 'Chromosomes', text: 'Height is proportional to physical length; the pinch marks the approximate centromere. The strip beside each chromosome shows record density; boxes are QTL intervals and triangles meta-QTL, coloured by trait.' },
    ],
  },
  {
    id: 'linkage-maps', title: 'Linkage maps', url: '/data/linkage-maps', height: 1180,
    prep: async (p) => { await p.getByText('Viewable (marker order)').waitFor({ timeout: 90000 }); await p.waitForTimeout(1500); await p.evaluate(() => window.scrollTo(0, 250)) },
    intro: 'The SoyBase genetic maps behind the QTL. Records published only in cM were placed on Wm82.a4 through these maps.',
    callouts: [
      { find: (p) => p.locator('.card', { hasText: 'Viewable (marker order)' }).first(), side: 'top', label: 'Maps', text: 'All 26 maps have their marker positions and can be drawn.' },
      { find: (p) => p.locator('select').first(), side: 'left', label: 'Choose a map', text: 'The consensus maps (GmComposite1999, GmComposite2003) and the population maps of individual studies.' },
    ],
  },
  {
    id: 'hotspots', title: 'QTL hotspots', url: '/hotspots', height: 1180,
    prep: async (p) => { await p.getByText('significant 1-Mb windows').waitFor({ timeout: 90000 }); await p.evaluate(() => window.scrollTo(0, 330)) },
    intro: 'Hotspots are regions where more independent studies map QTL than chance would give: candidates for loci that act on several traits or recur across populations and environments.',
    callouts: [
      { find: (p) => p.getByText('significant 1-Mb windows'), side: 'bottom', label: 'Summary', text: 'Number of hotspots, the share of the genome they cover and how many studies a 1-Mb window needs to be significant.' },
      { find: (p) => p.locator('svg[aria-label="Hotspots on the 20 soybean chromosomes"]'), side: 'left', label: 'Karyotype', text: 'All 20 chromosomes to scale with hotspots in violet. Click a chromosome to show its profile below.' },
      { find: (p) => p.locator('svg[aria-label^="Studies per 1-Mb window"]'), side: 'top', label: 'Study profile', text: 'Independent studies per 1-Mb window along the chosen chromosome; hover a bar for its counts. The dashed line is the significance threshold.' },
    ],
  },
  {
    id: 'expression', title: 'Gene expression and prioritisation', url: '/expression?region=Gm05%3A39-42%20Mb&trait=Seed%20oil%20and%20fatty%20acids', height: 1080,
    prep: async (p) => { await p.locator('button[aria-label^="Expression profile of"]').first().waitFor({ timeout: 90000 }); await p.getByText('One point each for').scrollIntoViewIfNeeded(); await p.evaluate(() => window.scrollBy(0, -260)) },
    intro: 'The genes of a QTL interval, hotspot or region, ranked for follow-up by expression in the tissues where the trait is formed, annotation and reported candidate genes. Expression comes from the Williams 82 gene atlas (199 RNA-seq samples in 29 tissues; Sreedasyam et al. 2023). Here: the seed-oil hotspot on Gm05.',
    callouts: [
      { find: (p) => p.getByRole('combobox').filter({ hasText: /resistance|Seed|Yield|tolerance/ }).first(), side: 'right', label: 'Trait', text: 'The trait decides which tissues count and which annotation words match: seed for oil and protein, root for nematodes, leaf for most foliar diseases.' },
      { find: (p) => p.locator('tbody tr').first().locator('td').nth(3), side: 'bottom', label: 'Evidence', text: 'One point each: Expr expressed in the trait tissues, Pref preferentially there, Func annotation matches the trait, Cand proposed as a candidate gene by a study.' },
      { find: (p) => p.locator('button[aria-label^="Expression profile of"]').first(), side: 'bottom', label: 'Profile', text: 'The gene in 29 tissues from root and nodule to seed, coloured by tissue group. Click it, or the gene ID, for the gene card.' },
      { find: (p) => p.getByRole('button', { name: 'CSV' }).first(), side: 'left', label: 'Download', text: 'The ranked list with every evidence column, as CSV.' },
    ],
  },
  // Worked example: soybean cyst nematode resistance followed from the records to a gene. Rhg1 on Gm18 is used
  // because the answer is known (the Rhg1 copy-number locus: an amino acid transporter, alpha-SNAP and WI12),
  // so a reader can check the tools against it.
  {
    id: 'metaqtl', title: 'Meta-QTL', url: '/data/metaqtl', height: 1080,
    intro: 'A meta-QTL is one locus agreed on by several independent studies. Each is fitted from the QTL that overlap it, so its interval is narrower than any single study reported, and it carries the genes that fall inside it.',
    callouts: [
      { find: (p) => p.locator('tbody tr').first(), side: 'bottom', label: 'One meta-QTL', text: 'Its chromosome and interval on Wm82.a4, the number of QTL and of independent studies behind it, and the traits those studies measured.' },
      { find: (p) => p.getByRole('button', { name: 'Columns' }), side: 'bottom', label: 'Columns', text: 'Show or hide columns: the confidence interval, the component QTL, the genes inside, the trait categories.' },
      { find: (p) => p.getByRole('button', { name: /^Glyma\./ }).first(), side: 'left', label: 'Genes inside', text: 'The annotated genes in the interval. Click one for its expression profile and its collinear partners in PGDD 2.0.' },
      { find: (p) => p.getByRole('button', { name: 'Export CSV' }), side: 'top', label: 'Export CSV', text: 'The meta-QTL as a table, with their members, for use elsewhere.' },
    ],
  },
  {
    id: 'manhattan', title: 'Manhattan plot', url: '/manhattan', height: 1020,
    intro: 'Every GWAS association in the database on one axis, chromosome by chromosome. It answers a question a table cannot: where the signal is concentrated across the genome, and how strong it is relative to everything else reported.',
    callouts: [
      { find: (p) => p.locator('label', { hasText: 'Trait' }).first(), side: 'right', label: 'Trait', text: 'Draw one trait at a time, or all of them together to see which parts of the genome are busy whatever the trait.' },
      { find: (p) => p.locator('label', { hasText: 'Source' }).first(), side: 'right', label: 'Source', text: 'Associations from the curated spreadsheet, from SoyBase, or from the papers read automatically, separately or together.' },
      { find: (p) => p.locator('label', { hasText: 'Threshold' }).first(), side: 'bottom', label: 'Threshold', text: 'The significance line. The default, −log10 P = 7.3, is the conventional genome-wide 5×10⁻⁸; move it to see how many associations survive a stricter or looser bar.' },
      { find: (p) => p.locator('svg').first(), side: 'top', label: 'The plot', text: 'One point per association, placed at its Wm82.a4 coordinate. Hover a point for the trait, the study and the P value.' },
    ],
  },
  {
    id: 'synteny', title: 'Synteny: the same locus in other legumes', url: '/synteny', height: 1040,
    intro: 'A soybean QTL often has a counterpart in common bean, cowpea or peanut. This asks PGDD 2.0, live, which genes sit in the collinear block around a soybean gene, so a locus mapped here can be looked for there.',
    callouts: [
      { find: (p) => p.locator('label', { hasText: 'Gene id' }), side: 'right', label: 'Gene', text: 'A Glyma gene id, as PGDD 2.0 knows it. The examples below run a search in one click.' },
      { find: (p) => p.locator('label', { hasText: 'Genome' }), side: 'right', label: 'Genome', text: 'Which genome to compare with: common bean, wild soybean, cowpea, peanut, Medicago and the rest of what PGDD holds for legumes.' },
      { find: (p) => p.locator('label', { hasText: 'QTL window' }), side: 'bottom', label: 'Window', text: 'How far either side of the gene to look. A wider window finds more partners but less certainly collinear ones.' },
      { find: (p) => p.getByRole('button', { name: /Common bean:/ }).first(), side: 'left', label: 'Worked example', text: 'Rhg1 in common bean: the gene, its block and the soybean genes around it, each linked into PGDD 2.0.' },
    ],
  },
  {
    id: 'cloned-genes', title: 'Cloned genes', url: '/data/cloned-genes', height: 1020,
    intro: 'The soybean genes whose function has been established, with the trait they control and the paper that cloned them. These are the end point a QTL study aims at, and the check on a candidate: a gene already cloned for the trait is the first thing to look for inside an interval.',
    callouts: [
      { find: (p) => p.locator('tbody tr').first(), side: 'bottom', label: 'One gene', text: 'Its symbol, its Glyma identifier on Wm82.a4, the trait, how it was cloned and the reference.' },
      { find: (p) => p.getByRole('button', { name: 'Columns' }), side: 'bottom', label: 'Columns', text: 'Add the position, the mutant phenotype or the method, and sort by any column.' },
      { find: (p) => p.getByRole('button', { name: 'Export CSV' }), side: 'top', label: 'Export CSV', text: 'The whole list, to check against your own candidates.' },
    ],
  },
  {
    id: 'convert', title: 'Converting coordinates between assemblies', url: '/convert', height: 980,
    intro: 'Soybean QTL have been published on Wm82.a1, a2, a4 and on ZH13. A position means nothing without its assembly, so this converts one to another using the alignments the database was built with, and says when it cannot.',
    callouts: [
      { find: (p) => p.getByRole('button', { name: 'Convert' }), side: 'top', label: 'Convert', text: 'Give a position or an interval and the assembly it is on; the answer is its place on the others.' },
      { find: (p) => p.getByText('Method').first(), side: 'left', label: 'How it works', text: 'What was aligned to what, how a position is carried across, and what happens to an interval whose ends land on different chromosomes: it is reported as unresolved rather than forced.' },
    ],
  },
  {
    id: 'example-trait', title: 'Worked example 1: find the QTL for a trait', url: '/search?q=cyst&chromosome=Gm18', height: 1000,
    prep: async (p) => { await p.getByText('QTL records match').waitFor({ timeout: 90000 }); await p.evaluate(() => window.scrollTo(0, 235)) },
    intro: 'Suppose you want the genes behind resistance to soybean cyst nematode (SCN), the pathogen that causes the largest yield losses of soybean in the United States. Type cyst in the search box and choose chromosome Gm18: the table lists every SCN QTL and GWAS association on that chromosome.',
    callouts: [
      { find: (p) => p.getByPlaceholder(/^QTL, trait, marker, Glyma gene ID/), side: 'top', label: 'Trait word', text: 'Any word of the trait or parameter: cyst finds every soybean cyst nematode record, whatever the HG type or race tested.' },
      { find: (p) => p.locator('label', { hasText: 'Chromosome' }).locator('select'), side: 'bottom', label: 'Chromosome', text: 'Limit the list to Gm18.' },
      { find: (p) => p.getByText('QTL records match'), side: 'right', label: 'Matches', text: 'Sort by position: many of the records sit near the top of the chromosome, around 1.6 Mb.' },
    ],
  },
  {
    id: 'example-region', title: 'Worked example 2: what else maps to the region', url: '/search?q=Gm18%3A1.5-1.8%20Mb', height: 980,
    prep: async (p) => { await p.getByText('Overlapping this region').waitFor({ timeout: 90000 }); await p.getByText('Overlapping this region').scrollIntoViewIfNeeded(); await p.evaluate(() => window.scrollBy(0, -330)) },
    intro: 'Search the region itself, Gm18:1.5-1.8 Mb. The summary shows how many records overlap it and that it lies in the strongest hotspot of the genome, where more independent studies map QTL than anywhere else, most of them for SCN resistance.',
    callouts: [
      { find: (p) => p.getByText('Overlapping this region'), side: 'right', label: 'Overlapping records', text: 'QTL and GWAS associations whose Wm82.a4 intervals overlap the region.' },
      { find: (p) => p.getByText(/In hotspots?:/).last(), side: 'right', label: 'Hotspot', text: 'The hotspot and the number of independent studies behind it.' },
      { find: (p) => p.getByRole('link', { name: /Ranked genes/ }).first(), side: 'bottom', label: 'Ranked genes', text: 'Opens the genes of the region ranked for a trait (next step).' },
    ],
  },
  {
    id: 'example-genes', title: 'Worked example 3: rank the genes at Rhg1', url: '/expression?region=Gm18%3A1600000-1680000&label=Rhg1%20locus&trait=Nematode%20resistance', height: 1080,
    prep: async (p) => { await p.locator('button[aria-label^="Expression profile of"]').first().waitFor({ timeout: 90000 }); await p.getByText('One point each for').scrollIntoViewIfNeeded(); await p.evaluate(() => window.scrollBy(0, -260)) },
    intro: 'Narrow to Gm18:1.60-1.68 Mb, the Rhg1 locus. The interval holds 14 genes, all expressed. With the trait set to Nematode resistance, root is the trait tissue, and Glyma.18G022500, alpha-SNAP (alpha-soluble NSF attachment protein, one of the three Rhg1 genes), ranks first: well expressed in root (mean 112 TPM) and annotated with a function that matches.',
    callouts: [
      { find: (p) => p.getByRole('combobox').filter({ hasText: /resistance|Seed|Yield|tolerance/ }).first(), side: 'right', label: 'Trait', text: 'Nematode resistance: root tissues count, and nematode-resistance annotation words (alpha-SNAP, SHMT, amino acid transporter) match.' },
      { find: (p) => p.locator('tbody tr').first().locator('td').nth(3), side: 'bottom', label: 'Evidence', text: 'Expr and Func are lit for alpha-SNAP. Pref is not: the gene is expressed in most tissues, as expected for a housekeeping vesicle-trafficking protein.' },
      { find: (p) => p.locator('button[aria-label^="Expression profile of"]').first(), side: 'bottom', label: 'Profile', text: 'Hover for the TPM in each tissue.' },
    ],
  },
  {
    id: 'example-card', title: 'Worked example 4: check the candidate gene', url: '/expression?region=Gm18%3A1600000-1680000&label=Rhg1%20locus&trait=Nematode%20resistance', height: 1150,
    prep: async (p) => { await p.locator('button[aria-label^="Expression profile of"]').first().click({ timeout: 90000 }); await p.locator('[role=dialog]').getByText('Highest in').waitFor({ timeout: 30000 }) },
    intro: 'The gene card shows the expression in every tissue and loads, live from PGDD 2.0, the collinear blocks that contain the gene in wild soybean, common bean, peanut and other legumes. From here, the markers of the source studies and the gene sequence (Phytozome) lead to marker design or validation.',
    callouts: [
      { find: (p) => p.locator('[role=dialog]').getByText('Highest in'), side: 'left', label: 'Expression', text: 'TPM in the 29 tissues grouped root, nodule, shoot, leaf, flower and seed, with the peak group and tissue specificity (τ).' },
      { find: (p) => p.locator('[role=dialog]').getByText('Synteny in other legume genomes'), side: 'left', label: 'Synteny', text: 'One row per genome with the partner gene and the block, and a microsynteny grid of the neighbouring genes. An empty cell does not prove a gene is missing.' },
      { find: (p) => p.locator('[role=dialog]').getByRole('link', { name: /Phytozome/ }), side: 'left', label: 'Sequence', text: 'Phytozome gene report and genome browser for the gene model and sequence.' },
    ],
  },
]

;(async () => {
  fs.mkdirSync(RAW, { recursive: true })
  const browser = await chromium.launch({ executablePath: process.env.CHROME })
  const out = []
  for (const [i, s] of SECTIONS.entries()) {
    const page = await browser.newPage({ viewport: { width: W, height: s.height }, deviceScaleFactor: SCALE })
    await page.goto(BASE + s.url, { waitUntil: 'networkidle' })
    await page.waitForTimeout(1500)
    if (s.prep) await s.prep(page)
    await page.waitForTimeout(600)
    const file = `${String(i + 1).padStart(2, '0')}-${s.id}.png`
    const callouts = []
    for (const c of s.callouts) {
      let box = null
      try { box = await c.find(page).first().boundingBox({ timeout: 5000 }) } catch (e) { /* reported below */ }
      const visible = box && box.y + box.height > 0 && box.y < s.height && box.width > 0
      if (!visible) { console.log(`  ! ${s.id}: "${c.label}" not on screen - left out`); continue }
      callouts.push({ n: callouts.length + 1, label: c.label, text: c.text, side: c.side, box })
    }
    await page.screenshot({ path: path.join(RAW, file) })
    await page.close()
    out.push({ id: s.id, title: s.title, intro: s.intro, image: file, width: W * SCALE, height: s.height * SCALE, scale: SCALE, callouts })
    console.log(`${file}  ${callouts.length}/${s.callouts.length} callouts`)
  }
  await browser.close()
  fs.writeFileSync(path.join(RAW, 'sections.json'), JSON.stringify(out, null, 2))
})().catch((e) => { console.error(e); process.exit(1) })
