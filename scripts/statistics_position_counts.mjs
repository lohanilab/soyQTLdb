// Keep the R report's map-position counts identical to the live map.
// The map parser also understands Mb/cM suffixes and physical coordinates embedded in marker
// names, so a separate R regex would drift from what the site shows.
import { build } from 'esbuild'
import { readFileSync } from 'node:fs'
import Papa from 'papaparse'

const compiled = await build({
  entryPoints: ['src/lib/map.ts'], bundle: true, platform: 'node',
  format: 'esm', write: false,
})
const moduleUrl = `data:text/javascript;base64,${Buffer.from(compiled.outputFiles[0].contents).toString('base64')}`
const { normalizeChromosome, parsePositionInterval, qtlPhysicalPoint } = await import(moduleUrl)
const rows = Papa.parse(readFileSync(process.argv[2] || 'public/data/qtl.csv', 'utf8'), {
  header: true, skipEmptyLines: true,
}).data

let physical = 0
let genetic = 0
let unresolved = 0
for (const row of rows) {
  const chr = normalizeChromosome(row.chromosome)
  if (chr && qtlPhysicalPoint(row, chr) !== null) physical++
  else if (chr && parsePositionInterval(row.position_interval || '').point !== null) genetic++
  else unresolved++
}
process.stdout.write(`${physical},${genetic},${unresolved}\n`)
