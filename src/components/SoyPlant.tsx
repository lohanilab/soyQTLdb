import CropScene, { SceneLabel } from './CropScene'

const LABELS: SceneLabel[] = [
  { part: 'flower', name: 'Flowering and maturity', traits: ['Phenology and maturity'], x: 4, y: 5 },
  { part: 'stem', name: 'Height, branching, nodes', traits: ['Plant morphology'], x: 4, y: 24 },
  { part: 'leaf', name: 'Fungal and oomycete disease', traits: ['Fungal and oomycete resistance'], x: 100, y: 4, side: 'right' },
  { part: 'leaf', name: 'Drought, flood, salt and iron', traits: ['Abiotic stress tolerance'], x: 100, y: 17, side: 'right' },
  { part: 'pod', name: 'Yield', traits: ['Yield'], x: 4, y: 43 },
  { part: 'seed', name: 'Seed oil and fatty acids', traits: ['Seed oil and fatty acids'], x: 100, y: 31, side: 'right' },
  { part: 'seed', name: 'Seed protein', traits: ['Seed protein and amino acids'], x: 100, y: 43.5, side: 'right' },
  { part: 'seed', name: 'Seed size and weight', traits: ['Seed size and weight'], x: 100, y: 56, side: 'right' },
  { part: 'root', name: 'Cyst and root-knot nematodes', traits: ['Nematode resistance'], x: 4, y: 73, light: true },
  { part: 'nodule', name: 'Roots and nodules', traits: ['Root and nodulation'], x: 100, y: 78, side: 'right', light: true },
]

function Tri({ x, y, r, s = 1 }: { x: number; y: number; r: number; s?: number }) {
  return (
    <g transform={`translate(${x} ${y}) rotate(${r}) scale(${s})`}>
      <path d="M0 0V-48" stroke="#4d8a4f" strokeWidth="3.4" strokeLinecap="round" />
      {([[0, -44, 0, 1.08, '#5aa35f'], [-2, -34, -78, 0.96, '#3f8a49'], [2, -34, 78, 0.96, '#4b9655']] as const).map(([a, b, t, k, c], i) => (
        <g key={i} transform={`translate(${a} ${b}) rotate(${t}) scale(${k})`}>
          <path d="M0 0C-30 -10 -32 -44 0 -72C32 -44 30 -10 0 0Z" fill={c} />
          <path d="M0 -2V-62M0 -18L-15 -30M0 -18L15 -30M0 -34L-12 -46M0 -34L12 -46" stroke="#a9d6a4" strokeWidth="1.3" fill="none" />
        </g>
      ))}
    </g>
  )
}
const POD = 'M0 0C12 4 16 16 15 26C18 36 17 46 14 54C16 66 10 82 -2 92C-10 80 -14 66 -12 54C-16 44 -16 34 -12 25C-15 14 -10 4 0 0Z'
function Pod({ x, y, r, s = 1, open }: { x: number; y: number; r: number; s?: number; open?: boolean }) {
  return (
    <g transform={`translate(${x} ${y}) rotate(${r}) scale(${s})`}>
      <path d="M0 -12V2" stroke="#7d9a52" strokeWidth="3" />
      <path d={POD} fill={open ? '#d9c06a' : '#a8bf5c'} />
      {open
        ? <><path d={POD} transform="translate(0 5) scale(.78 .9)" fill="#f3e7b8" />{[20, 43, 66].map((c) => <g key={c}><ellipse cx="1" cy={c} rx="9.5" ry="10.5" fill="#f0cf6b" /><path d="M-3 -4v7" transform={`translate(1 ${c})`} stroke="#7a5a22" strokeWidth="2.4" strokeLinecap="round" /><path d="M4 -6c2 2 3 5 2 8" transform={`translate(1 ${c})`} stroke="#fff6d6" strokeWidth="2" fill="none" strokeLinecap="round" /></g>)}</>
        : <path d="M-6 16C0 22 6 22 9 17M-7 42C0 48 7 47 9 42M-6 66C0 70 5 69 7 65M-10 6l-5 -4M13 12l6 -3M15 34l6 -1M-14 34l-6 0M14 60l6 2M-12 62l-6 2" stroke="#7f9640" strokeWidth="1.7" fill="none" strokeLinecap="round" />}
    </g>
  )
}
function Flower({ x, y }: { x: number; y: number }) {
  return <g transform={`translate(${x} ${y})`}><path d="M0 3C-17 1 -16 -19 0 -20C16 -19 17 1 0 3Z" fill="#a77bd0" /><path d="M0 4C-9 3 -11 -6 -3 -8L0 -5L3 -8C11 -6 9 3 0 4Z" fill="#6f42a6" /></g>
}

export default function SoyPlant({ counts }: { counts: Record<string, number> }) {
  return (
    <CropScene counts={counts} labels={LABELS} listClass="bg-[#13281d] text-white" stage="max-w-[780px] lg:h-[740px]">
      {(dim) => (
        <svg viewBox="0 -44 780 784" className="block h-auto w-full lg:h-full" role="img" aria-label="A soybean plant with violet flowers, hairy pods and nodules on its roots">
          <rect y="-44" width="780" height="544" fill="#eceaf6" className="lg:hidden" /><rect y="500" width="780" height="240" fill="#13281d" className="lg:hidden" />
          <g className="plant-sway">
            <g style={dim('stem', 'pod')} fill="none" stroke="#5b8f55" strokeLinecap="round">
              <path d="M390 504C386 400 394 260 390 90" strokeWidth="10" /><path d="M390 440C350 412 318 384 292 336" strokeWidth="6" /><path d="M390 420C432 392 462 364 488 316" strokeWidth="6" />
              <path d="M391 320C362 298 340 270 326 236" strokeWidth="5" /><path d="M391 290C420 268 440 240 454 206" strokeWidth="5" />
            </g>
            <g style={dim('leaf')}>
              <Tri x={390} y={98} r={0} s={1.02} /><Tri x={326} y={240} r={-38} s={0.98} /><Tri x={454} y={210} r={38} s={0.98} /><Tri x={292} y={340} r={-52} s={1.05} /><Tri x={488} y={320} r={52} s={1.05} />
              <Tri x={388} y={196} r={-58} s={0.72} /><Tri x={392} y={176} r={58} s={0.72} />
            </g>
            <g style={dim('flower')}><Flower x={372} y={262} /><Flower x={410} y={248} /><Flower x={402} y={270} /><Flower x={378} y={148} /><Flower x={404} y={138} /></g>
            <g style={dim('pod', 'seed')}><Pod x={372} y={330} r={24} s={0.95} /><Pod x={360} y={398} r={32} s={1} /><Pod x={330} y={372} r={14} s={0.9} /><Pod x={386} y={372} r={6} s={0.86} /></g>
            <g style={dim('seed', 'pod')}><Pod x={418} y={342} r={-22} s={1.2} open /><Pod x={452} y={384} r={-34} s={1.05} open /></g>
          </g>
          <g style={dim('root', 'nodule')} fill="none" stroke="#cbb58d" strokeLinecap="round">
            <path d="M390 502C394 570 384 640 392 726" strokeWidth="7" /><path d="M390 530C340 552 300 580 262 640" strokeWidth="4" /><path d="M391 540C440 560 480 592 522 650" strokeWidth="4" />
            <path d="M389 590C356 612 338 650 324 700" strokeWidth="3" /><path d="M389 600C424 622 440 660 452 706" strokeWidth="3" /><path d="M318 566C300 600 296 640 292 676M462 576C486 610 490 646 494 684" strokeWidth="2.4" />
          </g>
          <g style={dim('nodule')}>
            {([[352, 548, 8], [322, 568, 9], [296, 596, 7], [274, 622, 8], [428, 556, 9], [458, 576, 7], [486, 604, 9], [508, 634, 7], [366, 606, 7], [342, 640, 8], [416, 618, 8], [440, 662, 7], [394, 640, 8], [386, 684, 7], [298, 640, 6], [490, 652, 6]] as const).map(([x, y, r], i) => (
              <g key={i}><circle cx={x} cy={y} r={r} fill="#e08f8a" /><circle cx={x - r / 3} cy={y - r / 3} r={r / 3} fill="#f6c6bf" /></g>
            ))}
          </g>
        </svg>
      )}
    </CropScene>
  )
}
