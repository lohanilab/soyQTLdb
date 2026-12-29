import { FormEvent, useEffect, useState } from 'react'
import { Link, useNavigate } from 'react-router-dom'
import { BarChart3, Check, Copy, Dna, Flame, GitBranch, Map as MapIcon, Search, Sprout } from 'lucide-react'
import { dataUrl } from '../lib/dataUrl'
import NewsList from '../components/NewsList'
import { useNews } from '../lib/news'

import SoyPlant from '../components/SoyPlant'
import ChromosomeFigure from '../components/ChromosomeFigure'

const BASE = import.meta.env.BASE_URL

// Where to start: worked examples that exist in this database.
const TASKS = [
  { icon: GitBranch, title: "Follow a cultivar to its founders", text: "Walk a cultivar back through its parents to the Asian introductions behind it.", to: "/pedigree", example: "Williams 82 and its ancestors" },
  { icon: Dna, title: "Open the Rhg1 locus", text: "Nematode resistance on Gm18: the studies that mapped it and the genes inside.", to: "/search?q=Gm18%3A1.5-1.8%20Mb", example: "Gm18:1.5-1.8 Mb" },
  { icon: Sprout, title: "Seed oil and protein", text: "Two of the most mapped soybean traits, usually pulling in opposite directions.", to: "/search?q=seed%20protein", example: "seed protein loci" },
  { icon: BarChart3, title: "Which gene is it?", text: "Rank the genes under a QTL by where they are expressed.", to: "/expression?region=Gm18%3A1600000-1680000&label=Rhg1%20locus&trait=Nematode%20resistance", example: "candidates at Rhg1" },
  { icon: Flame, title: "Regions mapped again and again", text: "Windows with more independent studies than chance allows.", to: "/hotspots", example: "soybean hotspots" },
  { icon: MapIcon, title: "See all 20 chromosomes", text: "Ideogram, circos and landscape views, coloured by trait.", to: "/map", example: "genome map" },
]

const EXAMPLES = ['Soybean cyst nematode', 'Seed oil', 'Glyma.18G022500', 'Gm18:1.5-1.8 Mb', 'Satt309', 'Flowering time']

const CITATION = 'SoybeanQTLdb v1.0: a curated database of soybean QTL, GWAS associations and meta-QTL on the Williams 82 a4 genome, part of the PlantQTLdb consortium. https://chibba.agtec.uga.edu/PlantQTLdb (manuscript in preparation; until it appears, please cite the original studies and SoyBase).'

type Stats = { qtl: number; gwas: number; mqtl: number; placed: number; studies: number; traits: [string, number][]; cloned: number; pubs: number }
const EMPTY: Stats = { qtl: 0, gwas: 0, mqtl: 0, placed: 0, studies: 0, traits: [], cloned: 0, pubs: 0 }

export default function Home() {
  const news = useNews()
  const [loaded, setStats] = useState<Stats | null>(null)
  const stats = loaded ?? EMPTY
  const navigate = useNavigate()
  const [q, setQ] = useState('')
  const [copied, setCopied] = useState(false)
  const [hs, setHs] = useState<{ n_hotspots: number; by_chromosome: Record<string, number> } | null>(null)
  const [ped, setPed] = useState<{ n_lines: number; n_edges: number; n_founders_labelled: number;
    max_generations: number; top_founders: { founder: string; lines: number }[] } | null>(null)
  useEffect(() => { fetch(dataUrl('home_stats.json')).then((r) => r.json()).then(setStats).catch(() => {}) }, [])
  useEffect(() => { fetch(`${BASE}data/hotspots_summary.json`).then((r) => r.json()).then(setHs).catch(() => {}) }, [])
  useEffect(() => { fetch(`${BASE}data/pedigree_summary.json`).then((r) => r.json()).then(setPed).catch(() => {}) }, [])

  const onSearch = (e: FormEvent) => {
    e.preventDefault()
    navigate(q.trim() ? `/search?q=${encodeURIComponent(q.trim())}` : '/search')
  }
  const copyCitation = async () => {
    try { await navigator.clipboard.writeText(CITATION); setCopied(true); setTimeout(() => setCopied(false), 1800) } catch {}
  }
  const n = (v: number) => (!loaded ? '…' : v.toLocaleString())

  const sceneCounts = Object.fromEntries(stats.traits)
  const below = (<><dl className="grid grid-cols-2 gap-x-6 gap-y-4 xl:grid-cols-[repeat(4,auto)]">
        {([['QTL', stats.qtl, '/search?type=QTL'], ['GWAS loci', stats.gwas, '/search?type=GWAS'], ['Meta-QTL', stats.mqtl, '/data/metaqtl'], ['Cloned genes', stats.cloned, '/data/cloned-genes']] as [string, number | undefined, string][]).map(([l, v, to]) => (
          <Link key={l} to={to} className="group"><dd className="font-serif text-3xl font-bold tabular-nums">{n(v as number)}</dd><dt className="text-[15px] opacity-85 group-hover:underline">{l}</dt></Link>
        ))}
      </dl>
      <p className="flex flex-wrap items-center gap-x-4 text-[15px]"><span className="opacity-80">Try</span>
        {EXAMPLES.map((t) => <button key={t} onClick={() => navigate(`/search?q=${encodeURIComponent(t)}`)} className="py-1.5 underline decoration-current/40 underline-offset-4 hover:decoration-current">{t}</button>)}
      </p></>)

  return (
    <div className="-mx-4 -mt-6 sm:-mx-6 lg:-mx-10 lg:-mt-8 2xl:-mx-14">
      <section className="crop-hero">
        <div className="mx-auto grid max-w-[1600px] lg:grid-cols-[minmax(0,780px)_minmax(0,1fr)]">
          <div className="bg-[#eceaf6] px-5 pb-8 pt-10 sm:px-8 lg:bg-transparent lg:px-12 lg:py-0 lg:order-2" >
            <div className="flex flex-col justify-center lg:h-[514px]">
              <h1 className="font-serif text-4xl font-bold leading-[1.06] text-wheat-900 sm:text-5xl xl:text-[3.7rem]">Mapped from flower to nodule</h1>
              <p className="mt-4 max-w-xl text-lg text-wheat-800">{`A soybean plant sets violet flowers, fills its pods with oil and protein, and feeds itself through its roots. Pick a part, or search ${n(stats.qtl + stats.gwas)} published loci.`}</p>
              <form onSubmit={onSearch} className="mt-6 flex max-w-xl overflow-hidden rounded-md bg-white shadow-[0_2px_0_rgba(0,0,0,.25)]">
                <input value={q} onChange={(e) => setQ(e.target.value)} placeholder="Trait, gene, marker or region" aria-label="Search SoybeanQTLdb" className="h-14 min-w-0 flex-1 bg-transparent px-4 text-lg text-wheat-900 outline-none" />
                <button type="submit" className="flex w-16 items-center justify-center bg-[#13281d] text-white" aria-label="Search"><Search className="h-6 w-6" /></button>
              </form>
            </div>
            <div className="hidden flex-col justify-center gap-4 text-white lg:flex lg:h-[226px]">{below}</div>
          </div>
          <SoyPlant counts={sceneCounts} />
          <div className="space-y-6 bg-[#13281d] px-5 pb-10 pt-4 text-white sm:px-8 lg:hidden">{below}</div>
        </div>
      </section>
      <div className="mx-auto max-w-[1600px] space-y-16 px-5 py-14 sm:px-8 lg:px-12">
      <section>
        <h2 className="font-serif text-3xl font-bold text-wheat-900">Twenty chromosomes, twenty pods</h2>
        <p className="mb-6 mt-2 max-w-3xl text-lg text-wheat-600">Each bead is a two-megabase stretch; the larger the bead, the more independent studies mapped a trait there. Violet beads are the most studied. Select one to open its loci.</p>
        <ChromosomeFigure kind="pods" />
      </section>
      <section>
        <h2 className="font-serif text-3xl font-bold text-wheat-900">Start with a question</h2>
        <div className="mt-6 grid gap-x-12 gap-y-9 md:grid-cols-2 xl:grid-cols-3">
          {TASKS.map(({ title, text, to, example }) => (
            <div key={title} className="border-t-[3px] border-wheat-900 pt-3"><h3 className="font-serif text-xl font-bold text-wheat-900">{title}</h3><p className="mt-1 text-wheat-700">{text}</p><Link to={to} className="mt-2 inline-block py-1 font-semibold text-green-700 underline underline-offset-4 hover:text-green-900">{example}</Link></div>
          ))}
        </div>
      </section>

      <section>
        <h2 className="font-serif text-3xl font-bold text-wheat-900">All trait groups</h2>
        <ul className="mt-4 columns-1 gap-12 sm:columns-2 xl:columns-3">
          {stats.traits.map(([name, count]) => (
            <li key={name} className="break-inside-avoid border-b border-wheat-200"><Link to={`/search?trait=${encodeURIComponent(name)}`} className="flex justify-between gap-4 py-2 hover:underline"><span>{name}</span><span className="tabular-nums text-wheat-600">{count.toLocaleString()}</span></Link></li>
          ))}
        </ul>
      </section>

      {/* WHAT IS IN HERE */}
      <section>
        <div className="flex items-end justify-between">
          <h2 className="text-2xl font-bold text-wheat-900">What the soybean collection covers</h2>
          <Link to="/downloads" className="text-sm font-semibold text-green-700 hover:underline">Every table as CSV</Link>
        </div>
        <div className="mt-5 grid gap-4 sm:grid-cols-2 xl:grid-cols-3">
          {([
            ['Mapped loci', `${n(stats.qtl + stats.gwas)} QTL and GWAS associations from ${n(stats.pubs)} publications, each with its trait as published, population, method, and interval on Wm82.a4`, '/data/qtl'],
            ['Meta-QTL', `${n(stats.mqtl)} loci agreed on by several independent studies, fitted from the records themselves, with the genes inside each one`, '/data/metaqtl'],
            ['Hotspots', `${hs ? n(hs.n_hotspots) : '—'} regions carrying more independent studies than chance allows, tested by permutation`, '/hotspots'],
            ['Genes and expression', `${n(stats.cloned)} cloned genes, ranked candidates inside every interval, and expression across 29 tissues`, '/expression'],
            ['Pedigree', ped
              ? `${n(ped.n_lines)} cultivars and breeding lines, ${n(ped.n_edges)} parent links, back ${ped.max_generations} generations to the ${n(ped.n_founders_labelled)} founders of the US crop`
              : 'Who every cultivar descends from, and how related two lines are', '/pedigree'],
            ['Synteny and duplication', 'Every gene placed in wild soybean, common bean, peanut and other legumes through PGDD 2.0, with the pangenome of 60 sequenced soybean genomes', '/synteny'],
          ] as [string, string, string][]).map(([title, text, to]) => (
            <Link key={title} to={to} className="card card-hover">
              <h3 className="font-bold text-wheat-900">{title}</h3>
              <p className="mt-1 text-sm leading-relaxed text-wheat-600">{text}</p>
            </Link>
          ))}
        </div>
        {ped && ped.top_founders?.length > 0 && (
          <p className="mt-4 text-sm text-wheat-600">
            Four introductions — {ped.top_founders.slice(0, 4).map((f) => f.founder).join(', ')} — stand behind most
            of the US crop: each is an ancestor of more than {n(Math.round(ped.top_founders[3].lines / 1000) * 1000)}{' '}
            lines in the pedigree. <Link className="font-semibold text-green-700 hover:underline" to="/pedigree">See how narrow the base is</Link>
          </p>
        )}
      </section>

      {/* PGDD */}
      <section className="flex flex-col items-start gap-5 rounded-2xl border border-green-200 bg-green-50 p-6 sm:flex-row sm:items-center">
        <img src={`${BASE}images/logos/pgdd.png`} alt="PGDD 2.0" className="h-14 w-auto rounded-lg bg-white p-2" loading="lazy" />
        <div className="flex-1">
          <h2 className="text-lg font-bold text-wheat-900">Most soybean genes have a twin</h2>
          <p className="mt-1 text-sm leading-relaxed text-wheat-700">
            Two rounds of genome duplication left soybean with paired copies of most genes. Before settling on a candidate, check whether its twin sits under a QTL too; gene cards show both, with their matches in other legumes.
          </p>
        </div>
        <a className="btn" href="https://chibba.agtec.uga.edu/" target="_blank" rel="noreferrer">Visit PGDD 2.0</a>
      </section>

      <div className="grid gap-8 lg:grid-cols-2">
        {news.items.length > 0 && (
          <section>
            <h2 className="text-xl font-bold text-wheat-900">News</h2>
            <div className="card mt-4 px-5 py-1"><NewsList items={news.items.slice(0, 3)} /></div>
          </section>
        )}
        <section>
          <h2 className="text-xl font-bold text-wheat-900">How to cite</h2>
          <div className="card mt-4">
            <p className="text-sm leading-relaxed text-wheat-700">{CITATION}</p>
            <button className="btn-primary mt-4" onClick={copyCitation}>
              {copied ? <><Check className="h-4 w-4" /> Copied</> : <><Copy className="h-4 w-4" /> Copy citation</>}
            </button>
          </div>
        </section>
      </div>
      </div>
    </div>
  )
}
