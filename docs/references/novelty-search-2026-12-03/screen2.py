import json
import re
import sys

base = '/private/tmp/claude-501/s/709384425071/scratchpad/novelty2'
recs = json.load(open(base + '_records.json'))

known = [
    'Comparison of Aggregated N-of-1 Trials with Parallel and Crossover',
    'Designing Robust N-of-1 Studies for Precision Medicine',
    'Power and Design Issues in Crossover-Based N-Of-1',
    'Comparison of crossover and parallel',
    'A Comparison of Four Methods for the Analysis of N-of-1',
    'Behavioral carry-over effect and power',
    'Two-Arm Crossover Randomized Controlled Trial Versus Meta-Analysis',
    'Comparison of Bayesian Networks, G-estimation',
    'Penalized GEE for Complex Carry-Over',
    'Optimizing Aggregated N-Of-1 Trial Designs',
    'Analysis of N-of-1 trials using Bayesian distributed lag',
    'Statistical methods for testing carryover effects',
]
found = 0
for k in known:
    hit = [r for r in recs if k.lower() in r['title'].lower()]
    found += bool(hit)
    print('FOUND  ' if hit else 'MISSING', k[:60])
print('recall on known items:', found, 'of', len(known))

sim = re.compile(r'simulat|monte carlo', re.I)
plc = re.compile(r'placebo|expectan|nonspecific|non-specific|non specific', re.I)
nat = re.compile(r'natural history|regression to the mean|time trend|time-varying|time varying|spontaneous|drift|natural course|natural variability', re.I)
des = re.compile(r'crossover|cross-over|n-of-1|n of 1|discontinuation|withdrawal|trial design|study design|design', re.I)
nof = re.compile(r'crossover|cross-over|n-of-1|n of 1', re.I)
trend = re.compile(r'period effect|time trend|drift|trend|placebo response', re.I)
car = re.compile(r'carry-?over', re.I)

mode = sys.argv[1]
n = int(sys.argv[2])
width = int(sys.argv[3]) if len(sys.argv) > 3 else 0
out = []
for r in recs:
    t = r['title'] + ' ' + r['abstract']
    if mode == 'F' and sim.search(t) and plc.search(t) and nat.search(t) and des.search(t):
        out.append(r)
    elif mode == 'P' and sim.search(t) and nof.search(t) and trend.search(t) and car.search(t):
        out.append(r)
out.sort(key=lambda r: -(r['cited'] or 0))
print(mode, len(out), 'records')
for i, r in enumerate(out[:n]):
    print(i, r['year'], '|', r['first'], '|', r['title'][:120])
    if width:
        print('    ', r['abstract'][:width].replace('\n', ' '))
