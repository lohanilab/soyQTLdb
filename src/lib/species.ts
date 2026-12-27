/**
 * Everything that differs between the species databases built on this framework (WheatQTLdb, SoybeanQTLdb, ...).
 * The rest of the site reads these constants; a new species is a new copy of this file plus its data.
 */
export const SPECIES = {
  id: 'soybean',
  db: 'SoybeanQTLdb',
  dbAccent: ['Soybean', 'QTL', 'db'] as [string, string, string],
  version: 'v1.0',
  tagline: 'Curated soybean QTL',
  latin: 'Glycine max',
  common: 'soybean',
  commonPlural: 'soybean',
  /** Organ the trait-tissue rules call the harvested product (wheat: grain). */
  seedOrgan: 'seed',
  assembly: {
    short: 'Wm82.a4',
    long: 'Williams 82 reference genome, assembly 4 (Wm82.a4, Wm82.gnm4)',
    url: 'https://data.legumeinfo.org/Glycine/max/genomes/Wm82.gnm4.4PTR/',
  },
  chromosomes: [
    'Gm01', 'Gm02', 'Gm03', 'Gm04', 'Gm05', 'Gm06', 'Gm07', 'Gm08', 'Gm09', 'Gm10',
    'Gm11', 'Gm12', 'Gm13', 'Gm14', 'Gm15', 'Gm16', 'Gm17', 'Gm18', 'Gm19', 'Gm20',
  ],
  /** Wm82.a4 pseudomolecule lengths (bp), from the LIS datastore genome index. */
  lengths: {
    Gm01: 57932355, Gm02: 50400358, Gm03: 46951866, Gm04: 51203389, Gm05: 42274530,
    Gm06: 50945864, Gm07: 44949256, Gm08: 47227184, Gm09: 50572668, Gm10: 51638687,
    Gm11: 39643745, Gm12: 41531199, Gm13: 45225048, Gm14: 49893278, Gm15: 53754295,
    Gm16: 38112070, Gm17: 41740656, Gm18: 58286270, Gm19: 51272880, Gm20: 47846026,
  } as Record<string, number>,
  /**
   * Approximate centromere positions (fraction from the top): the middle of the longest gene-poor stretch
   * (4-Mb running mean of Wm82.a4 gene density below its 30th percentile), i.e. the pericentromeric
   * heterochromatin. Drawn as a constriction for orientation only.
   */
  centromeres: {
    Gm01: 0.311, Gm02: 0.486, Gm03: 0.506, Gm04: 0.518, Gm05: 0.449, Gm06: 0.574, Gm07: 0.601,
    Gm08: 0.641, Gm09: 0.509, Gm10: 0.407, Gm11: 0.675, Gm12: 0.62, Gm13: 0.149, Gm14: 0.722,
    Gm15: 0.605, Gm16: 0.387, Gm17: 0.569, Gm18: 0.523, Gm19: 0.366, Gm20: 0.366,
  } as Record<string, number>,
  centromereNote: 'Centromeres are approximate: the middle of the gene-poor pericentromeric region of each Wm82.a4 chromosome.',
  /** Subgenomes, if any (wheat A/B/D). Soybean is a palaeopolyploid with no named subgenomes. */
  subgenomes: [] as string[],
  traitCategories: [
    'Fungal resistance',
    'Bacterial resistance',
    'Viral resistance',
    'Nematode resistance',
    'Insect resistance',
    'Parasitic plant resistance',
    'Drought tolerance',
    'Heat tolerance',
    'Cold tolerance',
    'Salt tolerance',
    'Waterlogging tolerance',
    'Nutrient use efficiency',
    'Lodging resistance',
    'Herbicide tolerance',
    'Yield',
    'Grain and seed morphology',
    'Grain quality and composition',
    'Phenology and maturity',
    'Plant morphology',
    'Root traits',
    'Physiology',
    'Reproductive biology',
    'Other',
  ] as const,
  traitColors: {
    "Fungal resistance": "#b02418",
    "Bacterial resistance": "#d4572a",
    "Viral resistance": "#8c2155",
    "Nematode resistance": "#a8336a",
    "Insect resistance": "#c2185b",
    "Parasitic plant resistance": "#7a1f3d",
    "Drought tolerance": "#1f6f8b",
    "Heat tolerance": "#e07b39",
    "Cold tolerance": "#4a90c2",
    "Salt tolerance": "#2a5c8a",
    "Waterlogging tolerance": "#1a7f8e",
    "Nutrient use efficiency": "#5c5ca8",
    "Lodging resistance": "#6b4fa0",
    "Herbicide tolerance": "#8e6fc4",
    "Yield": "#2e7d32",
    "Grain and seed morphology": "#c9973f",
    "Grain quality and composition": "#a16207",
    "Phenology and maturity": "#0f9178",
    "Plant morphology": "#a05a2c",
    "Root traits": "#5d4037",
    "Physiology": "#00796b",
    "Reproductive biology": "#9c6b1f",
    "Other": "#9aa0a6",
  } as Record<string, string>,
  traitClasses: {
    'Biotic stress': ['Fungal resistance', 'Bacterial resistance', 'Viral resistance', 'Nematode resistance', 'Insect resistance', 'Parasitic plant resistance'],
    'Abiotic stress': ['Drought tolerance', 'Heat tolerance', 'Cold tolerance', 'Salt tolerance', 'Waterlogging tolerance', 'Nutrient use efficiency', 'Lodging resistance', 'Herbicide tolerance'],
    'Yield and its components': ['Yield', 'Grain and seed morphology'],
    'Quality': ['Grain quality and composition'],
    'Development': ['Phenology and maturity', 'Plant morphology', 'Root traits', 'Physiology', 'Reproductive biology'],
    'Other': ['Other'],
  } as Record<string, string[]>,
  /** Trait category -> tissue group whose expression counts as "relevant" in the gene ranking. */
  traitTissue: {
    Yield: 'seed', 'Seed size and weight': 'seed', 'Seed oil and fatty acids': 'seed',
    'Seed protein and amino acids': 'seed', 'Seed composition (other)': 'seed', 'Seed appearance': 'seed',
    'Nematode resistance': 'root', 'Root and nodulation': 'root', 'Fungal and oomycete resistance': 'leaf',
    'Insect resistance': 'leaf', 'Viral and bacterial resistance': 'leaf', 'Abiotic stress tolerance': 'leaf',
    'Phenology and maturity': 'shoot', 'Plant morphology': 'shoot', Physiology: 'leaf', Other: 'leaf',
  } as Record<string, string>,
  /** Gene models of the reference annotation. */
  geneId: /^Glyma\.\d{2}G\d{6}$/,
  pgdd: {
    url: 'https://chibba.agtec.uga.edu',
    code: 'Glyma',
    /** PGDD 2.0 locus id of a gene of the reference annotation. */
    locus: (gene: string) => `Glyma_${gene}.1`,
    partners: [
      ['Glyso', 'wild soybean (G. soja)'], ['Pvu2', 'common bean'], ['Vun', 'cowpea'], ['Medtr', 'Medicago truncatula'], ['Ahy', 'peanut'],
    ] as [string, string][],
    /** PGDD 2.0 species pangenome (synteny-constrained pan-genes across the cultivar genomes). */
    pangenome: 'Glycine_max',
    /** Same-genome comparison (soybean's two WGDs leave most genes with a paralogue). */
    selfPlot: true,
  },
  links: {
    gene: (g: string) => `https://legumeinfo.org/tools/search/gene?q=${encodeURIComponent(g)}`,
    geneLabel: 'LegumeInfo',
    genomeBrowser: 'https://www.soybase.org/',
    community: [
      { name: 'SoyBase', url: 'https://www.soybase.org/' },
      { name: 'LegumeInfo (LIS)', url: 'https://legumeinfo.org/' },
    ],
  },
  contactEmail: '',
} as const

export type SpeciesTraitCategory = (typeof SPECIES.traitCategories)[number]
