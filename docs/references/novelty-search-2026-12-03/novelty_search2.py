import json
import re
import sys
import time
import urllib.parse
import urllib.request

OUT = '/private/tmp/claude-501/s/709384425071/scratchpad/novelty2'
HEADERS = {'User-Agent': 'literature-screening-script'}


def get(url):
    err = ''
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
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


# (label, OpenAlex boolean, Europe PMC boolean)
QUERIES = [
    ('B1 N-of-1 simulation',
     '("N-of-1" OR "n of 1" OR "single-patient trial" OR "aggregated N-of-1") AND (simulation OR simulated OR "Monte Carlo")',
     '(TITLE_ABS:"N-of-1" OR TITLE_ABS:"aggregated N-of-1") AND (TITLE_ABS:simulat* OR TITLE_ABS:"Monte Carlo")'),
    ('B2 crossover carryover simulation',
     '(crossover OR "cross-over") AND (simulation OR simulated OR "Monte Carlo") AND (carryover OR "carry-over" OR washout)',
     '(TITLE_ABS:crossover OR TITLE_ABS:"cross-over") AND (TITLE_ABS:simulat* OR TITLE_ABS:"Monte Carlo") AND (TITLE_ABS:carryover OR TITLE_ABS:"carry-over" OR TITLE_ABS:washout)'),
    ('B3 placebo components simulation design',
     '(placebo AND (expectancy OR "natural history" OR "regression to the mean")) AND (simulation OR simulated OR "Monte Carlo") AND ("trial design" OR crossover OR "N-of-1" OR withdrawal OR discontinuation)',
     '(TITLE_ABS:placebo AND (TITLE_ABS:expectancy OR TITLE_ABS:"natural history" OR TITLE_ABS:"regression to the mean")) AND (TITLE_ABS:simulat* OR TITLE_ABS:"Monte Carlo") AND (TITLE_ABS:"trial design" OR TITLE_ABS:crossover OR TITLE_ABS:"N-of-1" OR TITLE_ABS:withdrawal OR TITLE_ABS:discontinuation)'),
    ('B4 predictive biomarker crossover N-of-1',
     '("predictive biomarker" OR "biomarker-by-treatment" OR "treatment-biomarker interaction" OR "biomarker by treatment") AND (crossover OR "N-of-1")',
     '(TITLE_ABS:"predictive biomarker" OR TITLE_ABS:"biomarker-by-treatment" OR TITLE_ABS:"treatment-biomarker interaction") AND (TITLE_ABS:crossover OR TITLE_ABS:"N-of-1")'),
    ('B5 additive drug placebo simulation',
     '(placebo AND ("drug effect" OR "drug-specific" OR "specific effect") AND (additive OR additivity)) AND (simulation OR simulated)',
     '(TITLE_ABS:placebo AND (TITLE_ABS:"drug effect" OR TITLE_ABS:"drug-specific") AND (TITLE_ABS:additive OR TITLE_ABS:additivity)) AND (TITLE_ABS:simulat*)'),
    ('B6 open-label blinded discontinuation',
     '("open-label" AND ("blinded discontinuation" OR "randomized withdrawal" OR "randomized discontinuation")) AND (simulation OR simulated OR power)',
     '(TITLE_ABS:"open-label" AND (TITLE_ABS:"blinded discontinuation" OR TITLE_ABS:"randomized withdrawal" OR TITLE_ABS:"randomized discontinuation")) AND (TITLE_ABS:simulat* OR TITLE_ABS:power)'),
    ('B7 drug-specific placebo trajectory simulation',
     '(placebo AND ("drug-specific" OR pharmacological) AND (trajectory OR "time course" OR Gompertz)) AND (simulation OR simulated)',
     '(TITLE_ABS:placebo AND (TITLE_ABS:"drug-specific" OR TITLE_ABS:pharmacological) AND (TITLE_ABS:trajectory OR TITLE_ABS:"time course" OR TITLE_ABS:Gompertz)) AND (TITLE_ABS:simulat*)'),
    ('B8 crossover trial simulation design comparison',
     '(crossover OR "cross-over") AND ("simulation study" OR "Monte Carlo") AND (power OR "type I error")',
     '(TITLE_ABS:crossover OR TITLE_ABS:"cross-over") AND (TITLE_ABS:"simulation study" OR TITLE_ABS:"Monte Carlo") AND (TITLE_ABS:power OR TITLE_ABS:"type I error")'),
]

records = {}
counts = []


def add(rec, source, query):
    key = (rec.get('doi') or '').lower() or rec.get('title', '').lower()
    if key not in records:
        rec['sources'] = []
        records[key] = rec
    records[key]['sources'].append(source + ': ' + query)


SELECT = 'id,doi,title,publication_year,cited_by_count,abstract_inverted_index,authorships'
for label, oa, ep in QUERIES:
    n_oa = 0
    for page in range(1, 8):
        url = ('https://api.openalex.org/works?filter=title_and_abstract.search:' +
               urllib.parse.quote(oa) + '&per-page=100&page=' + str(page) +
               '&select=' + SELECT)
        d = get(url)
        if page == 1:
            total_oa = d.get('meta', {}).get('count', 'err:' + str(d.get('error', ''))[:60])
        for w in d.get('results', []):
            auth = w.get('authorships') or []
            first = auth[0]['author']['display_name'] if auth else ''
            n_oa += 1
            add({'title': w.get('title') or '', 'year': w.get('publication_year'),
                 'doi': w.get('doi') or '', 'first': first,
                 'cited': w.get('cited_by_count'),
                 'abstract': abstract_from_index(w.get('abstract_inverted_index'))},
                'openalex', label)
        if len(d.get('results', [])) < 100:
            break
    url = ('https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=' +
           urllib.parse.quote(ep) + '&format=json&pageSize=1000&resultType=core')
    d = get(url)
    total_ep = d.get('hitCount', 'err:' + str(d.get('error', ''))[:60])
    n_ep = 0
    for w in d.get('resultList', {}).get('result', []):
        n_ep += 1
        add({'title': w.get('title') or '', 'year': w.get('pubYear'),
             'doi': ('https://doi.org/' + w['doi']) if w.get('doi') else '',
             'first': (w.get('authorString') or '').split(',')[0],
             'cited': w.get('citedByCount'),
             'abstract': w.get('abstractText') or ''},
            'europepmc', label)
    counts.append((label, total_oa, n_oa, total_ep, n_ep))
    print(label, '| openalex total', total_oa, 'retrieved', n_oa,
          '| europepmc total', total_ep, 'retrieved', n_ep, file=sys.stderr)

with open(OUT + '_records.json', 'w') as f:
    json.dump(list(records.values()), f)
with open(OUT + '_counts.json', 'w') as f:
    json.dump(counts, f)
print('unique records', len(records), file=sys.stderr)
