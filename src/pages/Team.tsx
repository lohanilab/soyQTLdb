import PageHero from '../components/PageHero'
import Avatar from '../components/Avatar'

interface Member {
  name: string
  role: string
  affiliation: string
}

const team: Member[] = [
  { name: 'Ankush Sharma', role: 'Developer and maintainer (SoybeanQTLdb, PlantQTLome, PGDD 2.0)', affiliation: 'University of Georgia, USA' },
]

export default function Team() {
  return (
    <div className="space-y-10">
      <PageHero
        eyebrow="People"
        title="Team"
        subtitle="Who builds and maintains SoybeanQTLdb, and whose data it is built on."
        image="soybean-field.jpg"
        variant="side"
      />

      <section>
        <h2 className="text-xl font-semibold text-wheat-900">Maintainers</h2>
        <div className="mt-4 grid gap-4 sm:grid-cols-2 lg:grid-cols-3">
          {team.map((m) => (
            <div key={m.name} className="card flex items-center gap-4 border-green-200">
              <Avatar name={m.name} size={56} />
              <div>
                <div className="font-semibold text-wheat-900">{m.name}</div>
                <div className="text-sm text-wheat-700">{m.role}</div>
                <div className="text-xs text-wheat-500">{m.affiliation}</div>
              </div>
            </div>
          ))}
        </div>
      </section>

      <div className="card">
        <h3 className="font-semibold text-wheat-900">The data behind it</h3>
        <p className="mt-2 text-sm leading-relaxed text-wheat-700">
          Most records come from SoyBase, the USDA-ARS soybean genetics database, whose curators have catalogued
          soybean QTL and GWAS studies for over two decades, and from SoyOmics. SoybeanQTLdb would not exist without
          their work or the authors of the studies themselves; each record links to its source.
        </p>
      </div>
    </div>
  )
}
