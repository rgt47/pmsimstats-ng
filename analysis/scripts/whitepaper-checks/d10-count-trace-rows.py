"""Classify the rows of the D10 trace table (run from the repo root)."""
import re

P = 'docs/consolidated/d10-registers-and-record.md'
t = open(P).read()
a = t.index('| Doc | Table | Source file')
b = t.index('Table: Number-trace master table')
rows = [[x.strip() for x in l.strip().strip('|').split('|')]
        for l in t[a:b].strip().split('\n')[2:]]
idre = re.compile(r'job \d|jobs? \d|\d{4}-\d\d|seed|commit|zeus|mercury|simrun|2026|rerun')
nonsim = re.compile(r'closed form|closed-form|derived|ceilings|\[CF\]|classification|observed|\[CSP\]|text|pointer|index|inspected')
noid = [r for r in rows if not idre.search(r[5])]
sim = [r for r in noid if not nonsim.search(r[6]) and not nonsim.search(r[5])]
print(len(rows), len(noid), len(sim))
