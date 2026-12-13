"""Extract the \note{} blocks of the compendium (run from the repo root).

Prints the counts used in D10 Section 3.17 and, with --clean, the clean
text of the 38 notes in lines 2138 to 4480.
"""
import re
import sys

PATH = 'analysis/report/compendium-mathematics.tex'
s = open(PATH).read()
res = []
for m in re.finditer(r'\\note\{', s):
  pos = m.end()
  d = 1
  j = pos
  while d > 0:
    c = s[j]
    if c == '\\':
      j += 2
      continue
    if c == '{':
      d += 1
    elif c == '}':
      d -= 1
    j += 1
  ln = s.count('\n', 0, m.start()) + 1
  res.append((ln, re.sub(r'\s+', ' ', s[pos:j - 1]).strip()))
sel = [r for r in res if 2138 <= r[0] <= 4480]


def clean(x):
  x = re.sub(r'\\code\{([^{}]*)\}', lambda m: '`' + m.group(1).replace('\\_', '_') + '`', x)
  x = re.sub(r'\\eqref\{([^{}]*)\}', r'(\1)', x)
  x = re.sub(r'\\ref\{([^{}]*)\}', r'\1', x)
  x = re.sub(r'\\(emph|textit)\{([^{}]*)\}', r'*\2*', x)
  x = re.sub(r'\\textbf\{([^{}]*)\}', r'**\1**', x)
  x = x.replace('\\S ', 'Section ').replace('\\S', 'Section ')
  x = x.replace('``', "'").replace("''", "'")
  x = x.replace('\\%', '%').replace('\\&', '&').replace('~', ' ')
  x = x.replace('\\ ', ' ').replace('\\_', '_')
  return re.sub(r'\s+', ' ', x).strip()


if '--clean' in sys.argv:
  for k, (ln, b) in enumerate(sel, 1):
    print('%d. Line %d. %s\n' % (k, ln, clean(b)))
else:
  starts = [ln for ln, b in res if re.match(r'\s*\(?\[?\*?\d{4}-\d\d-\d\d', b)]
  dated = [k for k, (ln, b) in enumerate(sel, 1)
           if re.search(r'\d{4}-\d\d-\d\d', b)]
  print('total', len(res), 'in range', len(sel))
  print('begin with date', len(starts),
        'outside range', len([x for x in starts if not 2138 <= x <= 4480]))
  print('in range containing a date', len(dated), dated)
