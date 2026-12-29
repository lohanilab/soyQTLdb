import { FormEvent, ReactNode, useEffect, useState } from 'react'
import { NavLink, Link, useLocation, useNavigate } from 'react-router-dom'
import { Menu, Search, X } from 'lucide-react'
import { ExprDialogHost } from './ExprProfile'
import { LocusDialogHost } from './LocusCard'
import { AssemblySelect } from '../lib/assemblyView'
import Consortium from './Consortium'

const BASE = import.meta.env.BASE_URL

// Sections as tabs; every page of the open section stands in the row under them.
const NAV: { title: string; items: [string, string][] }[] = [
  { title: "Genome", items: [["/map", "Genome map"], ["/hotspots", "QTL hotspots"], ["/manhattan", "Manhattan plot"], ["/expression", "Genes & expression"], ["/synteny", "Synteny search"], ["/pangenome", "Pangenome"]] },
  { title: "Loci", items: [["/search", "Search all"], ["/data/qtl", "QTL & GWAS"], ["/data/metaqtl", "Meta-QTL"], ["/data/multi-trait", "Multi-trait loci"], ["/data/cloned-genes", "Cloned genes"], ["/data/candidate-genes", "Candidate genes"], ["/data/eqtl", "Expression QTL"]] },
  { title: "Breeding", items: [["/pedigree", "Pedigree"], ["/data/linkage-maps", "Genetic maps"], ["/data/markers", "PCR markers"], ["/publications", "Publications"]] },
  { title: "Tools", items: [["/convert", "Assembly conversion"], ["/downloads", "Downloads"], ["/statistics", "Statistics"]] },
  { title: "Help", items: [["/tutorial", "Tutorial"], ["/faq", "Methods"], ["/about", "About"], ["/team", "Team"], ["/news", "News"], ["/links", "Related resources"], ["/credits", "How to cite"], ["/contact", "Contact"]] },
]
const sectionOf = (path: string) => Math.max(0, NAV.findIndex((g) => g.items.some(([to]) => path === to || path.startsWith(to + '/'))))

function TopSearch({ onDone }: { onDone?: () => void }) {
  const [q, setQ] = useState('')
  const navigate = useNavigate()
  const go = (e: FormEvent) => { e.preventDefault(); navigate(q.trim() ? `/search?q=${encodeURIComponent(q.trim())}` : '/search'); setQ(''); onDone?.() }
  return (
    <form onSubmit={go} className="flex h-11 w-full max-w-sm items-center gap-2 rounded-md border border-wheat-300 bg-white px-3 text-wheat-900 focus-within:border-green-600">
      <Search className="h-5 w-5 flex-shrink-0 text-wheat-500" />
      <input value={q} onChange={(e) => setQ(e.target.value)} placeholder="Trait, gene, marker" aria-label="Quick search" className="min-w-0 flex-1 bg-transparent outline-none placeholder:text-wheat-500" />
    </form>
  )
}

export default function Layout({ children }: { children: ReactNode }) {
  const path = useLocation().pathname
  const [open, setOpen] = useState(false)
  const [sec, setSec] = useState(sectionOf(path))
  useEffect(() => { window.scrollTo(0, 0); setOpen(false); setSec(sectionOf(path)) }, [path])

  return (
    <div className="min-h-screen">
      <header className="sticky top-0 z-30 bg-white border-b border-wheat-200">
        <div className="flex h-16 items-center gap-3 px-4 sm:gap-6 lg:h-[72px] lg:px-12">
          <Link to="/" aria-label="SoybeanQTLdb home" className="flex-shrink-0"><img src={`${BASE}images/logos/soybeanqtldb-logo.png`} alt="SoybeanQTLdb" className="h-11 w-auto object-contain lg:h-[52px]" /></Link>
          <div className="hidden flex-1 justify-center md:flex">{path !== '/' && <TopSearch />}</div>
          <AssemblySelect />
          <a href="https://chibba.agtec.uga.edu/PlantQTLdb" target="_blank" rel="noopener" className="hidden items-center gap-2 text-sm hover:underline xl:flex">
            <img src={`${BASE}images/logos/plantqtldb-mark.png`} alt="" className="h-7 w-auto" /><span>Part of <b>PlantQTLdb</b></span>
          </a>
          <button className="ml-auto grid h-11 w-11 flex-shrink-0 place-items-center md:ml-0 lg:hidden" onClick={() => setOpen(!open)} aria-expanded={open} aria-label="Menu">{open ? <X className="h-7 w-7" /> : <Menu className="h-7 w-7" />}</button>
        </div>
        <nav aria-label="Main" className="hidden lg:block">
          <div className="flex h-12 items-end gap-8 bg-white px-12" role="tablist" aria-label="Sections">
            {NAV.map((g, i) => (
              <button key={g.title} role="tab" aria-selected={i === sec} onClick={() => setSec(i)} onMouseEnter={() => setSec(i)}
                className={`h-11 border-b-4 px-1 font-serif text-lg font-semibold ${i === sec ? 'border-[#7a4bb0] text-wheat-900' : 'border-transparent text-wheat-600 hover:text-wheat-900'}`}>{g.title}</button>
            ))}
          </div>
          <div className="flex min-h-[46px] flex-wrap items-center gap-x-5 bg-[#f1ecf8] border-b border-[#ddd2ee] px-12" onMouseLeave={() => setSec(sectionOf(path))}>
            {NAV[sec].items.map(([to, label]) => (
              <NavLink key={to} to={to} end={to === '/data'} className={({ isActive }) => `text-[15px] font-medium rounded-full px-3.5 py-1 ${isActive ? 'bg-[#5b2f91] text-white' : 'text-wheat-800 hover:bg-white'}`}>{label}</NavLink>
            ))}
          </div>
        </nav>
        {open && (
          <nav aria-label="Menu" className="absolute inset-x-0 top-full h-[calc(100vh-4rem)] overflow-y-auto bg-white px-5 pb-10 pt-3 text-wheat-900 lg:hidden">
            <TopSearch onDone={() => setOpen(false)} />
            {NAV.map((g) => (
              <section key={g.title} className="mt-6"><h2 className="border-b-2 border-wheat-900 pb-1 font-serif text-xl font-bold">{g.title}</h2>
                <ul className="grid grid-cols-2 gap-x-5">{g.items.map(([to, label]) => <li key={to}><Link to={to} onClick={() => setOpen(false)} className="flex min-h-[46px] items-center border-b border-wheat-200 py-1">{label}</Link></li>)}</ul></section>
            ))}
          </nav>
        )}
      </header>

      <div className="flex flex-col overflow-x-clip">
          <main className="w-full min-w-0 flex-1 px-4 py-6 sm:px-6 lg:px-10 lg:py-8 2xl:px-14">{children}</main>
          <Consortium />
          <footer className="bg-[#13281d] px-4 py-10 text-sm text-wheat-200 sm:px-6 lg:px-10">
            <div className="mx-auto grid max-w-7xl gap-8 sm:grid-cols-2 lg:grid-cols-4">
              <div>
                <p className="text-lg font-extrabold text-white">SoybeanQTLdb</p>
                <p className="mt-2 max-w-xs">Please cite the original studies along with this database.</p>
              </div>
              {([
                ['Explore', [['/search', 'Search'], ['/map', 'Genome map'], ['/hotspots', 'QTL hotspots'], ['/expression', 'Genes and expression']]],
                ['Data', [['/data/qtl', 'QTL and GWAS'], ['/data/metaqtl', 'Meta-QTL'], ['/publications', 'Publications'], ['/downloads', 'Downloads']]],
                ['Help', [['/tutorial', 'Tutorial'], ['/faq', 'Methods'], ['/credits', 'How to cite'], ['/contact', 'Contact']]],
              ] as [string, [string, string][]][]).map(([t, l]) => (
                <div key={t}>
                  <p className="font-bold text-white">{t}</p>
                  <ul className="mt-2">{l.map(([to, label]) => <li key={to}><Link to={to} className="inline-block py-1 underline-offset-4 hover:text-white hover:underline">{label}</Link></li>)}</ul>
                </div>
              ))}
            </div>
            <p className="mx-auto mt-8 max-w-7xl text-wheat-300">© {new Date().getFullYear()} Ankush Sharma</p>
          </footer>
      </div>
      <ExprDialogHost /> <LocusDialogHost />
    </div>
  )
}
