"""Soybean trait -> one of the 16 site categories (src/lib/species.ts). First matching rule wins; order matters."""
import re

RULES = [
    ('Nematode resistance', r'nematode|\bscn\b|cyst|root-knot|\brkn\b|heterodera|meloidogyne|reniform'),
    ('Fungal and oomycete resistance', r'sclero|white mold|stem rot|sudden death|\bsds\b|phytoph|frogeye|rust|\bbsr\b|brown stem|phomopsis|rhizoc|fusarium|root rot|charcoal|pythium|anthracnose|cercospora|purple seed|downy mildew|powdery|lesion length|disease severity'),
    ('Viral and bacterial resistance', r'virus|\bsmv\b|ringspot|bacterial|pustule|blight'),
    ('Insect resistance', r'aphid|\brag\b|earworm|whitefly|beetle|pyralid|cutworm|borer|caterpillar|looper|leafhopper|insect|stink bug|defoliat'),
    ('Seed oil and fatty acids', r'\boil\b|fatty|linolen|linoleic|oleic|stearic|palmitic|\bfa1[68]|\bsfa\b|usfa|crude fat|essential oil'),
    ('Seed protein and amino acids', r'protein|amino|\baa\b|glycinin|conglycinin|\b(met|cys|lys|thr|trp|glu|leu|ser|ala|phe|tyr|gly|ile|val|pro|asp|arg|his)\b|l (tyr|ser|glu|thr|gly|phe)|seed n at'),
    ('Seed composition (other)', r'isoflavon|genist|daidz|glycit|aglycone|glucoside|sucrose|oligosacch|raffinose|stachyose|starch|tocopherol|phytate|agglutinin|calcium|cadmium|nickel|pectin|galactose|arabinose|fucose|glucose|polysacch|fiber|antioxidant|anthocyanin content|seed (acidic|basic) fraction|seed ash'),
    ('Seed appearance', r'seed coat|hilum|luster|seed shape|cracking|seed hardness|seed coat hardness|seed fragrance|seed viability|seed decay|winter hardiness|seedling, abnormal|mottl'),
    ('Seed size and weight', r'seed (weight|length|width|height|thickness|volume)|100-seed|seed .* ratio|seed size'),
    ('Yield', r'yield|seed set|seeds per plant|seed number|number of seeds|pod number|pods per node|pod weight|pod wall|seed per pod|seeds? per pod|seed abortion|total seed number|flower number|stem pod density|seed weight per plant|seed fill'),
    ('Abiotic stress tolerance', r'drought|wilt|flood|salt|salin|\bal tolerance|alumin|iron defic|fe effic|chlorosis|ozone|uv-b|\bmn\b|ph sensitiv|cold|heat|chlorimuron|herbicide|row spacing|stress|water use|\bwue\b|carbon isotope'),
    ('Root and nodulation', r'root|nodul|rhizob'),
    ('Plant morphology', r'flower (color|form)|pod color|pubescence'),
    ('Physiology', r'leaflet (chlorophyll|ash|weight|trigonelline|p\b|n\b|area, specific)|shoot fresh|carotenoid'),
    ('Phenology and maturity', r'reproduction|flower|bloom|maturity|matur|\br8\b|reproductive|vegetative period|growth duration|photoperiod|photo-thermal|days to|beginning|pod, beginning|seed, beginning|flowering to'),
    ('Plant morphology', r'height|lodging|stem|branch|internode|node number|node density|canopy|hypocotyl|pod dehiscence|pod shatter|leaflet|leaf (shape|length|width|area)|pubescence|petiole|growth habit|termination|shoot length|interbranch'),
    ('Physiology', r'chlorophyll|photosyn|photochemical|reflectance|carotenoid|flourescence|fluorescence|\bp use|p aquisition|p concentration|\bp\b|phosphatase|shoot weight|plant weight|stem weight|trigonelline|somatic emb|sprout|weight, specific|plant severity'),
]
_C = [(c, re.compile(p, re.I)) for c, p in RULES]


def category(trait: str, original: str = '') -> str:
    t = f'{trait} {original}'.lower()
    for c, rx in _C:
        if rx.search(t):
            return c
    return 'Other'


if __name__ == '__main__':
    import csv, collections, sys
    rows = list(csv.DictReader(open(sys.argv[1])))
    cnt = collections.Counter(category(r['trait'], r.get('trait_original', '')) for r in rows)
    print(cnt.most_common())
    other = collections.Counter(r['trait'].lower() for r in rows if category(r['trait'], r.get('trait_original', '')) == 'Other')
    print(other.most_common(40))
