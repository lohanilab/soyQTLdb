import { QTLRecord, MetaQTLRecord, EpistaticRecord } from './types'

import { SPECIES } from './species'

export const TRAIT_CATEGORIES = SPECIES.traitCategories

export type TraitCategory = (typeof TRAIT_CATEGORIES)[number]

// Main trait classes (Search "Trait class" filter, Statistics breakdown); every category is in exactly one.
export const TRAIT_MAJOR_CLASSES = Object.keys(SPECIES.traitClasses)

export type TraitMajorClass = string

export const TRAIT_HIERARCHY = SPECIES.traitClasses as Record<TraitMajorClass, TraitCategory[]>

const CATEGORY_TO_MAJOR: Record<string, TraitMajorClass> = {}
;(Object.keys(TRAIT_HIERARCHY) as TraitMajorClass[]).forEach((m) => {
  TRAIT_HIERARCHY[m].forEach((c) => (CATEGORY_TO_MAJOR[c] = m))
})

export function majorClassOf(category: string): TraitMajorClass {
  return CATEGORY_TO_MAJOR[category] ?? 'Others'
}


// The legend uses the soybean categories assigned by the export pipeline.
export const TRAIT_COLORS = SPECIES.traitColors as Record<TraitCategory, string>

export const CENTROMERE_POSITIONS: Record<string, number> = SPECIES.centromeres

export function centromerePosition(chromosome: string): number {
  return CENTROMERE_POSITIONS[chromosome] ?? 0.5
}

export const CHROMOSOME_LENGTHS: Record<string, number> = SPECIES.lengths

export function chromosomeLength(chromosome: string): number {
  return CHROMOSOME_LENGTHS[chromosome] ?? Math.max(...Object.values(CHROMOSOME_LENGTHS))
}

// One hue per subgenome where the species has named subgenomes; a single hue otherwise.
const SUBGENOME_HUES = [
  'text-[#e8a33d] dark:text-[#8a6220]', 'text-[#4f8fc0] dark:text-[#2f5878]', 'text-[#5fa777] dark:text-[#355e42]',
  'text-[#b07cc6] dark:text-[#6a4a78]',
]
export const GENOME_COLOR_CLASS: Record<string, string> = SPECIES.subgenomes.length
  ? Object.fromEntries(SPECIES.subgenomes.map((g, i) => [g, SUBGENOME_HUES[i % SUBGENOME_HUES.length]]))
  : { '': SUBGENOME_HUES[2] }

export function genomeOf(chromosome: string): string {
  if (!SPECIES.subgenomes.length) return ''
  const g = chromosome.slice(-1)
  return (SPECIES.subgenomes as readonly string[]).includes(g) ? g : ''
}

const CHR_LOOKUP = new Map<string, string>()
SPECIES.chromosomes.forEach((c) => {
  CHR_LOOKUP.set(c.toUpperCase(), c)
  const n = c.match(/(\d+)\s*$/)
  if (n) {
    CHR_LOOKUP.set(String(parseInt(n[1], 10)), c)
    CHR_LOOKUP.set(`GM${parseInt(n[1], 10)}`, c)
    CHR_LOOKUP.set(`CHR${n[1]}`, c)
    CHR_LOOKUP.set(`CHR${parseInt(n[1], 10)}`, c)
  }
})

export function normalizeChromosome(chromosome: string): string | null {
  const raw = (chromosome || '').toUpperCase().replace(/\s+/g, '').trim()
  if (!raw || raw === 'UN' || raw === 'UNKNOWN') return null
  return CHR_LOOKUP.get(raw) ?? null
}

export function normalizeSpecies(s: string): string {
  return s.trim().replace(/\s+/g, ' ')
}

export function chromosomeSortKey(chromosome: string): number {
  const i = (SPECIES.chromosomes as readonly string[]).indexOf(chromosome)
  return i < 0 ? 999 : i
}

export interface ParsedPosition {
  point: number | null
  start: number | null
  end: number | null
}

export function parsePositionInterval(value: string): ParsedPosition {
  const none: ParsedPosition = { point: null, start: null, end: null }
  let v = (value || '').replace(/,/g, '').trim()
  if (!v || v === '-' || v === 'NA' || v === 'N/A') return none

  // Normalize units and range separators before parsing a soybean interval.
  let scale = 1
  const unit = v.match(/^(.*\d)\s*(mbp|mb|bp|cm)\**$/i)
  if (unit) {
    v = unit[1].trim()
    if (unit[2].toLowerCase().startsWith('mb')) scale = 1e6
  }
  v = v
    .replace(/^(?:Gm|Chr)(?:0?[1-9]|1\d|20):\s*/i, '')
    .replace(/\*+$/, '')
    .replace(/\s*(?:—|–|−|~|\.\.|\bto\b)\s*/g, '-')
    .trim()
  const peak = v.match(/^(\d+(?:\.\d+)?)\/(?:-|(\d+(?:\.\d+)?-\d+(?:\.\d+)?))?$/)
  if (peak) {
    // Only a peak that lies inside its own interval is "peak / confidence
    // interval". "182/274.5-288.5" is a cM position beside a physical
    // interval - two coordinate systems in one cell - and stays unparsed.
    const [lo, hi] = (peak[2] ?? '').split('-').map(Number)
    if (peak[2] && !(Number(peak[1]) >= Math.min(lo, hi) && Number(peak[1]) <= Math.max(lo, hi))) return none
    v = peak[2] ? `${peak[1]}(${peak[2]})` : peak[1]
  }
  const bare = v.match(/^\((\d+(?:\.\d+)?-\d+(?:\.\d+)?)\)$/)
  if (bare) v = bare[1]

  const parsed = parsePlainPosition(v)
  if (scale === 1 || parsed.point === null) return parsed
  return {
    point: parsed.point * scale,
    start: parsed.start === null ? null : parsed.start * scale,
    end: parsed.end === null ? null : parsed.end * scale,
  }
}

function parsePlainPosition(v: string): ParsedPosition {
  // 46.8(43.5-50.1) or 46.8 (43.5-50.1) - the "(" must actually be present:
  // with it optional, a plain "667717050-670783640" range (no parens at all)
  // also satisfies this pattern via regex backtracking, since \d+ can give
  // up nearly all of its digits to the "point" group and leave just the
  // trailing digit(s) for "start" - e.g. point="66771705", start="0", end=
  // "670783640", corrupting the true start to 0 and making the interval
  // look like it spans from the chromosome origin. Requiring "(" (and its
  // matching ")") makes this pattern match ONLY genuine point+interval
  // strings, so a bare range correctly falls through to the next pattern.
  const paren = v.match(/^(\d+(?:\.\d+)?)\s*\(\s*(\d+(?:\.\d+)?)\s*[-–]\s*(\d+(?:\.\d+)?)\s*\)$/)
  if (paren) {
    const start = parseFloat(paren[2])
    const end = parseFloat(paren[3])
    return { point: parseFloat(paren[1]), start: Math.min(start, end), end: Math.max(start, end) }
  }

  // 100-110.9
  const range = v.match(/^(\d+(?:\.\d+)?)\s*[-–]\s*(\d+(?:\.\d+)?)$/)
  if (range) {
    const start = parseFloat(range[1])
    const end = parseFloat(range[2])
    const mid = (start + end) / 2
    return { point: mid, start: Math.min(start, end), end: Math.max(start, end) }
  }

  // single numeric value
  const single = v.match(/^(\d+(?:\.\d+)?)$/)
  if (single) {
    const point = parseFloat(single[1])
    return { point, start: point, end: point }
  }

  return { point: null, start: null, end: null }
}

// Whole-word substring match - unlike String.includes(), doesn't fire on a
// keyword that merely occurs INSIDE a longer, unrelated word (e.g. "oil"
// inside "soil", "nue" inside "continue").
function hasWord(haystack: string, word: string): boolean {
  return new RegExp(`\\b${word}\\b`).test(haystack)
}

const has = (c: string, ...words: string[]) => words.some((w) => c.includes(w))

// Records carry their category in `trait` (assigned by the data pipeline); free-text rules only as a fallback.
export const TRAIT_RULES: [TraitCategory, (c: string, t: string, p: string) => boolean][] = []

function fields(record: { trait?: string; parameter?: string }): [string, string, string] {
  const t = (record.trait || '').toLowerCase().trim()
  const p = (record.parameter || '').toLowerCase().trim()
  return [`${t} ${p}`, t, p]
}

const CATEGORY_SET = new Set<string>(TRAIT_CATEGORIES)

export function normalizeTrait(record: { trait?: string; parameter?: string }): TraitCategory {
  if (record.trait && CATEGORY_SET.has(record.trait)) return record.trait as TraitCategory
  const [c, t, p] = fields(record)
  for (const [category, matches] of TRAIT_RULES) if (matches(c, t, p)) return category
  return 'Other'
}

/**
 * Every category whose rule fires for this record, in priority order, not just
 * the winner. Used by scripts/audit/trait_overlap.ts to report where the
 * categories compete for the same records.
 */
export function matchingCategories(record: { trait?: string; parameter?: string }): TraitCategory[] {
  const [c, t, p] = fields(record)
  const out: TraitCategory[] = []
  for (const [category, matches] of TRAIT_RULES) {
    if (matches(c, t, p) && !out.includes(category)) out.push(category)
  }
  return out
}

// Finer-grained breakdown within the two categories that bundle several
// distinct nutrients under one label, matching the sub-categories of the
// curators' trait table (N / P / K use efficiency; Zn, Fe and Se content vs
// other minerals). The Search page only renders a sub-trait dropdown for a
// category present here.
export const TRAIT_SUBCATEGORIES: Partial<Record<TraitCategory, string[]>> = {}

// Sub-trait within 'Nutrient use efficiency' / 'Biofortification' only - null
// for every other category. Reads the same trait+parameter text as
// normalizeTrait so a record's sub-trait is always consistent with its
// category.
export function normalizeSubTrait(_record: { trait?: string; parameter?: string }): string | null {
  return null
}

// The multi-trait flag is supplied by scripts/soy/export_site.py.
export function multiTraitList(record: Pick<QTLRecord, 'parameter'>): string[] {
  return (record.parameter || '')
    .split(/[,&]/)
    .map((s) => s.trim())
    .filter(Boolean)
}

export function isMultiTraitQTL(record: Pick<QTLRecord, 'parameter' | 'multi_trait'>): boolean {
  return String((record as QTLRecord).multi_trait ?? '').toLowerCase() === 'yes'
}

/** Distinct locus x study key - the same locus reported for several traits is
 *  several records but ONE locus, which is what a "how many QTL" headline
 *  should reflect. */
export function locusKey(r: QTLRecord): string {
  return [r.qtl_name, r.associated_markers, r.chromosome, r.position_interval, r.doi].join('|')
}

export interface QTLItem {
  id: string
  type: 'qtl'
  chromosome: string
  point: number
  trait: TraitCategory
  name: string
  raw: QTLRecord
}

export interface MetaQTLItem {
  id: string
  type: 'metaqtl'
  chromosome: string
  point: number
  start: number
  end: number
  trait: TraitCategory
  name: string
  raw: MetaQTLRecord
}

export type MapItem = QTLItem | MetaQTLItem

// Per repo convention (see convert_datasets.py / scripts/metaqtl_circos_figure.R),
// a parsed position is treated as physical bp when any of its numbers is >=1000,
// otherwise it's a genetic-distance (cM) value from a linkage map. cM and bp
// don't scale linearly along a chromosome (recombination rate varies sharply
// near telomeres vs. centromeres), so a proportional cM->bp guess would give a
// false sense of physical precision. Physical-coordinate views (Circos,
// ideogram/karyotype) only plot records with a genuine physical position;
// cM-only records are excluded from those views rather than estimated onto
// the physical axis.
export function isPhysicalPosition(pos: ParsedPosition): boolean {
  return [pos.point, pos.start, pos.end].some((v) => v !== null && v >= 1000)
}

/**
 * Physical (bp) position of a QTL on its chromosome, or null if it has none.
 *
 * The position field is used when it is physical. Otherwise a coordinate
 * written into the marker name itself ("Gm18_1650000") is used - the same
 * rule the epistatic links already follow. A cM-only record returns null.
 */
export function qtlPhysicalPoint(r: QTLRecord, chr: string): number | null {
  const pos = parsePositionInterval(r.position_interval || '')
  if (pos.point !== null && isPhysicalPosition(pos)) return pos.point
  return markerPosition(r.associated_markers || '', chr)
}

export function prepareItems(qtl: QTLRecord[], metaqtl: MetaQTLRecord[]): MapItem[] {
  const items: MapItem[] = []

  qtl.forEach((r) => {
    const chr = normalizeChromosome(r.chromosome)
    if (!chr) return
    const point = qtlPhysicalPoint(r, chr)
    if (point === null) return
    items.push({
      id: r.id,
      type: 'qtl',
      chromosome: chr,
      point: Math.min(point, chromosomeLength(chr)),
      trait: normalizeTrait(r),
      name: r.qtl_name || r.id,
      raw: r,
    })
  })

  metaqtl.forEach((r) => {
    const chr = normalizeChromosome(r.chromosome)
    const pos = parsePositionInterval(r.position_interval || '')
    if (!chr || pos.point === null || !isPhysicalPosition(pos)) return
    const len = chromosomeLength(chr)
    const point = Math.min(pos.point, len)
    items.push({
      id: r.id,
      type: 'metaqtl',
      chromosome: chr,
      point,
      start: pos.start !== null ? Math.min(pos.start, len) : point,
      end: pos.end !== null ? Math.min(pos.end, len) : point,
      trait: normalizeTrait(r),
      name: r.mqtl_name || r.id,
      raw: r,
    })
  })

  return items
}

export interface EpistaticLink {
  id: string
  chromosome1: string
  point1: number
  chromosome2: string
  point2: number
  trait: TraitCategory
  name: string
  raw: EpistaticRecord
}

/**
 * Extract explicitly labelled soybean coordinates (Gm18_1650000 or Chr18:1650000).
 * Unlabelled marker IDs do not establish a physical position.
 */
export function markerPosition(marker: string, chromosome: string): number | null {
  if (!marker) return null
  const target = normalizeChromosome(chromosome)
  if (!target) return null
  const re = /\b((?:Gm|Chr)\d{1,2})[_:](\d+)\b/gi
  const coords: number[] = []
  for (const m of marker.matchAll(re)) {
    const bp = Number(m[2])
    if (normalizeChromosome(m[1]) === target && bp > 0 && bp <= chromosomeLength(target)) coords.push(bp)
  }
  if (coords.length === 0) return null
  return (Math.min(...coords) + Math.max(...coords)) / 2
}

/**
 * Convert epistatic QTL pairs into normalized links between two genomic points.
 *
 * The curated epistatic sheet frequently leaves position_interval2 blank while
 * still recording physical coordinates inside the marker names, so marker-derived
 * bp positions are preferred and position_interval is used as the fallback. A
 * pair is only plotted when BOTH loci resolve to a genuine physical (bp)
 * position; a cM-only fallback is not proportionally guessed onto the
 * physical axis (see isPhysicalPosition above) - such pairs are dropped here
 * rather than shown at a fabricated position.
 */
export function prepareEpistaticLinks(epistatic: EpistaticRecord[]): EpistaticLink[] {
  const resolve = (chr: string, marker?: string, interval?: string): number | null => {
    const fromMarker = markerPosition(marker || '', chr)
    if (fromMarker !== null) return fromMarker
    const point = parsePositionInterval(interval || '').point
    return point !== null && point >= 1000 ? point : null
  }

  const links: EpistaticLink[] = []
  epistatic.forEach((r) => {
    const chr1 = normalizeChromosome(r.chromosome1)
    const chr2 = normalizeChromosome(r.chromosome2)
    if (!chr1 || !chr2) return
    const p1 = resolve(chr1, r.markers1, r.position_interval1)
    const p2 = resolve(chr2, r.markers2, r.position_interval2)
    if (p1 === null || p2 === null) return
    links.push({
      id: r.id,
      chromosome1: chr1,
      point1: Math.min(p1, chromosomeLength(chr1)),
      chromosome2: chr2,
      point2: Math.min(p2, chromosomeLength(chr2)),
      trait: normalizeTrait(r as unknown as QTLRecord),
      name: [r.qtl1, r.qtl2].filter(Boolean).join(' × ') || r.id,
      raw: r,
    })
  })
  return links
}

export function chromosomeRanges(items: MapItem[]): Map<string, { min: number; max: number }> {
  const ranges = new Map<string, { min: number; max: number }>()
  items.forEach((item) => {
    const p = item.type === 'metaqtl' ? item.end : item.point
    if (!ranges.has(item.chromosome)) {
      ranges.set(item.chromosome, { min: p, max: p })
    } else {
      const r = ranges.get(item.chromosome)!
      r.min = Math.min(r.min, item.type === 'metaqtl' ? item.start : item.point)
      r.max = Math.max(r.max, p)
    }
  })
  return ranges
}

export function sortedChromosomes(items: MapItem[]): string[] {
  const ranges = chromosomeRanges(items)
  const chromosomes = Array.from(ranges.keys())
  return chromosomes.sort((a, b) => chromosomeSortKey(a) - chromosomeSortKey(b))
}
