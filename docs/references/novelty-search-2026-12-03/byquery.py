import json
import sys

base = '/private/tmp/claude-501/s/709384425071/scratchpad/novelty2'
recs = json.load(open(base + '_records.json'))
label = sys.argv[1]
cap = int(sys.argv[2])
out = [r for r in recs if any(label in s for s in r['sources'])]
out.sort(key=lambda r: -(r['cited'] or 0))
print(label, len(out))
for r in out[:cap]:
    print(r['year'], '|', r['first'], '|', r['title'][:118])
