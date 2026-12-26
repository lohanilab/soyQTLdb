"""public/data/map_loci.csv: marker positions (cM) of every SoyBase genetic map, for the linkage-map viewer."""
import csv, gzip, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
M = ROOT / 'data/raw/legumeinfo/maps'
n = 0
with open(ROOT / 'public/data/map_loci.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['map_id', 'marker', 'linkage_group', 'position_cm'])
    for d in sorted(M.iterdir()):
        for f in d.glob('*.mrk.tsv.gz'):
            short = d.name.split('.map.')[-1]
            for line in gzip.open(f, 'rt'):
                if line.startswith('#') or not line.strip():
                    continue
                p = line.rstrip('\n').split('\t')
                if len(p) < 3:
                    continue
                lg = re.sub(rf'^{re.escape(short)}_', '', p[1])
                w.writerow([d.name, p[0], lg, p[2]]); n += 1
print(n, 'map loci')
