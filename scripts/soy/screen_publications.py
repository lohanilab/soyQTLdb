"""Resolve open-access status (PMCID) for the publication catalogue and screen titles for mapping studies.
Writes data/literature/candidates.tsv (one row per publication)."""
import csv, json, os, re, time, urllib.parse, urllib.request
import openpyxl
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
wb = openpyxl.load_workbook(os.path.expanduser('~/Documents/projects/Soybean_QTL_Research_Database_2026-11-04.xlsx'), read_only=True)
it = wb['Publications'].iter_rows(values_only=True); h = next(it)
pubs = [dict(zip(h, r)) for r in it if any(r)]
API = 'https://www.ebi.ac.uk/europepmc/webservices/rest/search'
def q(query):
    url = API + '?' + urllib.parse.urlencode({'query': query, 'resultType': 'lite', 'format': 'json', 'pageSize': 1000})
    for t in range(4):
        try:
            return json.load(urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'qtl-db-builder/1.0'}), timeout=60))['resultList']['result']
        except Exception:
            time.sleep(3 * (t + 1))
    return []
by_pmid, by_doi = {}, {}
pm = [str(p['pmid']) for p in pubs if p.get('pmid')]
for i in range(0, len(pm), 80):
    for r in q('(' + ' OR '.join(f'EXT_ID:{x}' for x in pm[i:i+80]) + ') AND SRC:MED'):
        by_pmid[r.get('pmid')] = r
    time.sleep(0.3)
dois = [p['doi'] for p in pubs if p.get('doi') and not p.get('pmid')]
for i in range(0, len(dois), 40):
    for r in q('(' + ' OR '.join(f'DOI:"{d}"' for d in dois[i:i+40]) + ')'):
        if r.get('doi'): by_doi[r['doi'].lower()] = r
    time.sleep(0.3)
MAP = re.compile(r'\bqtls?\b|quantitative trait|gwas|genome-wide association|association (?:mapping|analysis|study)|linkage (?:map|analysis)|\bmapping\b|fine[- ]map|\bloci\b|\blocus\b|qtn|marker-trait|bulked segregant|\bbsa\b|haplotype', re.I)
NOT = re.compile(r'\breview\b|patent', re.I)
out = os.path.join(ROOT, 'data', 'literature', 'candidates.tsv')
n = {'oa': 0, 'map': 0, 'both': 0}
with open(out, 'w', newline='') as fh:
    w = csv.writer(fh, delimiter='\t')
    w.writerow(['publication_id', 'pmid', 'pmcid', 'doi', 'year', 'title', 'open_access', 'title_has_mapping', 'is_review', 'extraction_status', 'relevance_status'])
    for p in pubs:
        r = by_pmid.get(str(p.get('pmid') or '')) or by_doi.get((p.get('doi') or '').lower()) or {}
        pmc = r.get('pmcid') or ''
        oa = 'Y' if (r.get('isOpenAccess') == 'Y' and pmc) else ('pmc' if pmc else 'N')
        title = p.get('title') or r.get('title') or ''
        mp = 'Y' if MAP.search(title) else 'N'
        rv = 'Y' if NOT.search(str(p.get('publication_type') or '')) or title.lower().startswith('review') else 'N'
        n['oa'] += oa == 'Y'; n['map'] += mp == 'Y'; n['both'] += (oa == 'Y' and mp == 'Y' and rv == 'N')
        w.writerow([p['publication_id'], p.get('pmid') or r.get('pmid') or '', pmc, p.get('doi') or '', p.get('year') or '', title, oa, mp, rv, p.get('extraction_status'), p.get('relevance_status')])
print(len(pubs), 'publications;', n)
