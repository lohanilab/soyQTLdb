// Soybean reference assemblies. Lengths read from the LIS datastore genome indexes (data/raw/*.fai).
//
// Soybean QTL are reported on whichever assembly was current: SoyBase marker positions on Wm82.a1/a2/a4,
// SoyOmics on Zhonghuang 13. Positions are only comparable on one assembly, so the site shows everything on
// Wm82.a4 (the PGDD 2.0 "Glyma" genome) and keeps each record's published position alongside.

export interface Assembly {
  accession: string
  name: string
  cultivar: string
  year: number
  /** The reference everything is shown on. */
  primary: boolean
  lengths: Record<string, number>
}

export const ASSEMBLIES: Record<string, Assembly> = {
  'Wm82.a4': {
    accession: 'GCA_000004515.5',
    name: 'Wm82.a4',
    cultivar: 'Williams 82',
    year: 2021,
    primary: true,
    lengths: {'Gm01': 57932355, 'Gm02': 50400358, 'Gm03': 46951866, 'Gm04': 51203389, 'Gm05': 42274530, 'Gm06': 50945864, 'Gm07': 44949256, 'Gm08': 47227184, 'Gm09': 50572668, 'Gm10': 51638687, 'Gm11': 39643745, 'Gm12': 41531199, 'Gm13': 45225048, 'Gm14': 49893278, 'Gm15': 53754295, 'Gm16': 38112070, 'Gm17': 41740656, 'Gm18': 58286270, 'Gm19': 51272880, 'Gm20': 47846026},
  },
  'Wm82.a1': {
    accession: 'GCA_000004515.2',
    name: 'Wm82.a1',
    cultivar: 'Williams 82',
    year: 2010,
    primary: false,
    lengths: {'Gm01': 55915595, 'Gm02': 51656713, 'Gm03': 47781076, 'Gm04': 49243852, 'Gm05': 41936504, 'Gm06': 50722821, 'Gm07': 44683157, 'Gm08': 46995532, 'Gm09': 46843750, 'Gm10': 50969635, 'Gm11': 39172790, 'Gm12': 40113140, 'Gm13': 44408971, 'Gm14': 49711204, 'Gm15': 50939160, 'Gm16': 37397385, 'Gm17': 41906774, 'Gm18': 62308140, 'Gm19': 50589441, 'Gm20': 46773167},
  },
  'Wm82.a2': {
    accession: 'GCA_000004515.3',
    name: 'Wm82.a2',
    cultivar: 'Williams 82',
    year: 2015,
    primary: false,
    lengths: {'Gm01': 56831624, 'Gm02': 48577505, 'Gm03': 45779781, 'Gm04': 52389146, 'Gm05': 42234498, 'Gm06': 51416486, 'Gm07': 44630646, 'Gm08': 47837940, 'Gm09': 50189764, 'Gm10': 51566898, 'Gm11': 34766867, 'Gm12': 40091314, 'Gm13': 45874162, 'Gm14': 49042192, 'Gm15': 51756343, 'Gm16': 37887014, 'Gm17': 41641366, 'Gm18': 58018742, 'Gm19': 50746916, 'Gm20': 47904181},
  },
  'ZH13 v2': {
    accession: 'GCA_003349995.2',
    name: 'ZH13 v2',
    cultivar: 'Zhonghuang 13',
    year: 2019,
    primary: false,
    lengths: {'Gm01': 59249829, 'Gm02': 52160593, 'Gm03': 47695029, 'Gm04': 53978414, 'Gm05': 45299532, 'Gm06': 51952677, 'Gm07': 46590119, 'Gm08': 49896852, 'Gm09': 51486896, 'Gm10': 54067360, 'Gm11': 40746315, 'Gm12': 44494750, 'Gm13': 47100052, 'Gm14': 53013617, 'Gm15': 53421904, 'Gm16': 38265740, 'Gm17': 42350739, 'Gm18': 60669500, 'Gm19': 52317195, 'Gm20': 52284028},
  },
}

/** The assembly every position on the site is on. */
export const DEFAULT_ASSEMBLY = 'Wm82.a4'

export function assemblyFor(name?: string | null): Assembly | null {
  if (!name) return ASSEMBLIES[DEFAULT_ASSEMBLY] ?? null
  return ASSEMBLIES[name] ?? null
}

/** How much two assemblies differ on one chromosome, as a fraction. Used to
 *  tell a user how wrong an uncorrected cross-assembly comparison would be. */
export function lengthDelta(a: string, b: string, chromosome: string): number | null {
  const A = ASSEMBLIES[a]?.lengths[chromosome]
  const B = ASSEMBLIES[b]?.lengths[chromosome]
  if (!A || !B) return null
  return (B - A) / A
}

export function sameAssembly(a?: string | null, b?: string | null): boolean {
  return (a || DEFAULT_ASSEMBLY) === (b || DEFAULT_ASSEMBLY)
}

