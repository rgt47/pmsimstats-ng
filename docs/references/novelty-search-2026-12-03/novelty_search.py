import json
import re
import sys
import time
import urllib.parse
import urllib.request

OUT = '/private/tmp/claude-501/s/709384425071/scratchpad/novelty'
HEADERS = {'User-Agent': 'literature-screening-script'}


def get(url):
    req = urllib.request.Request(url, headers=HEADERS)
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.loads(r.read().decode('utf-8'))
        except Exception as e:
            err = str(e)
            time.sleep(2)
    return {'error': err}


def abstract_from_index(idx):
    if not idx:
        return ''
    words = []
    for w, positions in idx.items():
        for p in positions:
            words.append((p, w))
    return ' '.join(w for _, w in sorted(words))


QUERIES = [
    'simulation placebo response components drug-specific expectancy natural history trial design',
    'simulated trial data latent components placebo expectancy time-varying biomarker interaction N-of-1',
    'simulation framework crossover trial carryover placebo response expectancy',
    'N-of-1 simulation biomarker treatment interaction power design',
    'data-generating model placebo response natural history regression to the mean drug effect simulation',
    'aggregated N-of-1 trials simulation power design predictive biomarker',
    'simulation randomized withdrawal discontinuation design placebo response expectancy power',
    'open-label blinded discontinuation design simulation power biomarker',
]

records = {}


def add(rec, source, query):
    key = (rec.get('doi') or '').lower() or rec.get('title', '').lower()
    if key not in records:
        rec['sources'] = []
        records[key] = rec
    records[key]['sources'].append(source + ': ' + query)


# OpenAlex searches
SELECT = 'id,doi,title,publication_year,cited_by_count,abstract_inverted_index,authorships'
for q in QUERIES:
    url = ('https://api.openalex.org/works?search=' + urllib.parse.quote(q) +
           '&per-page=50&select=' + SELECT)
    d = get(url)
    for w in d.get('results', []):
        auth = w.get('authorships') or []
        first = auth[0]['author']['display_name'] if auth else ''
        add({'title': w.get('title') or '', 'year': w.get('publication_year'),
             'doi': w.get('doi') or '', 'first': first,
             'cited': w.get('cited_by_count'),
             'abstract': abstract_from_index(w.get('abstract_inverted_index'))},
            'openalex', q)
    print('openalex', len(d.get('results', [])), q, file=sys.stderr)

# Europe PMC searches
for q in QUERIES:
    url = ('https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=' +
           urllib.parse.quote(q) + '&format=json&pageSize=50&resultType=core')
    d = get(url)
    for w in d.get('resultList', {}).get('result', []):
        add({'title': w.get('title') or '', 'year': w.get('pubYear'),
             'doi': ('https://doi.org/' + w['doi']) if w.get('doi') else '',
             'first': (w.get('authorString') or '').split(',')[0],
             'cited': w.get('citedByCount'),
             'abstract': w.get('abstractText') or ''},
            'europepmc', q)
    print('europepmc', len(d.get('resultList', {}).get('result', [])), q,
          file=sys.stderr)

# Forward citations of Hendrickson et al. 2020 (OpenAlex and Europe PMC)
hd = get('https://api.openalex.org/works/doi:10.3389/fdgth.2020.00013?select=id,cited_by_count,referenced_works')
hid = (hd.get('id') or '').split('/')[-1]
print('hendrickson openalex id', hid, 'cited_by', hd.get('cited_by_count'),
      'refs', len(hd.get('referenced_works') or []), file=sys.stderr)
forward = []
if hid:
    cursor = '*'
    while cursor:
        url = ('https://api.openalex.org/works?filter=cites:' + hid +
               '&per-page=100&cursor=' + urllib.parse.quote(cursor) +
               '&select=' + SELECT)
        d = get(url)
        for w in d.get('results', []):
            auth = w.get('authorships') or []
            first = auth[0]['author']['display_name'] if auth else ''
            rec = {'title': w.get('title') or '', 'year': w.get('publication_year'),
                   'doi': w.get('doi') or '', 'first': first,
                   'cited': w.get('cited_by_count'),
                   'abstract': abstract_from_index(w.get('abstract_inverted_index'))}
            forward.append(rec)
            add(dict(rec), 'forward-citation-openalex', 'cites Hendrickson 2020')
        cursor = d.get('meta', {}).get('next_cursor')
        if not d.get('results'):
            break

epmc = get('https://www.ebi.ac.uk/europepmc/webservices/rest/MED/34713026/citations?format=json&pageSize=100')
for w in epmc.get('citationList', {}).get('citation', []):
    add({'title': w.get('title') or '', 'year': w.get('pubYear'),
         'doi': '', 'first': (w.get('authorString') or '').split(',')[0],
         'cited': w.get('citedByCount'), 'abstract': ''},
        'forward-citation-europepmc', 'cites Hendrickson 2020')
print('forward openalex', len(forward), 'forward europepmc',
      len(epmc.get('citationList', {}).get('citation', [])), file=sys.stderr)

# Backward references of Hendrickson et al. 2020
back = []
refs = hd.get('referenced_works') or []
for i in range(0, len(refs), 40):
    ids = '|'.join(r.split('/')[-1] for r in refs[i:i + 40])
    d = get('https://api.openalex.org/works?filter=openalex:' + ids +
            '&per-page=50&select=id,doi,title,publication_year')
    for w in d.get('results', []):
        back.append({'title': w.get('title'), 'year': w.get('publication_year'),
                     'doi': w.get('doi')})
print('backward refs resolved', len(back), file=sys.stderr)

with open(OUT + '_records.json', 'w') as f:
    json.dump(list(records.values()), f)
with open(OUT + '_forward.json', 'w') as f:
    json.dump(forward, f)
with open(OUT + '_backward.json', 'w') as f:
    json.dump(back, f)

# Screening filter
sim = re.compile(r'simulat|monte carlo', re.I)
comp = re.compile(r'placebo|expectan|natural history|regression to the mean|time-varying|time-dependent', re.I)
des = re.compile(r'crossover|cross-over|n-of-1|n of 1|discontinuation|withdrawal|trial design|study design', re.I)
cands = []
for r in records.values():
    text = r['title'] + ' ' + r['abstract']
    if sim.search(text) and comp.search(text) and des.search(text):
        cands.append(r)
print('unique records', len(records), 'screen-in', len(cands), file=sys.stderr)
with open(OUT + '_candidates.json', 'w') as f:
    json.dump(cands, f)
