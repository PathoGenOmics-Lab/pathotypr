#!/usr/bin/env python3
"""Count the published marker panels for the figures of the site.

    python3 docs/tools/make_panel.py LINEAGE_PANEL.tsv RESISTANCE_PANEL.tsv

Both files are on Zenodo, https://doi.org/10.5281/zenodo.19210043. The counts go to docs/data/panel.json.
"""
import collections
import json
import pathlib
import re
import sys

# the version that was counted, and the number of its record on Zenodo
VERSION, RECORD = '1.0.2', 21915539

lineage_file, resistance_file = sys.argv[1:3]
rows = [l.rstrip('\n').split('\t') for l in open(lineage_file) if l.strip() and not l.startswith('#')]
rows = [r for r in rows if r[0].isdigit()]
lineages = collections.Counter(r[3] for r in rows)
order = sorted(lineages, key=lambda k: (k[0] != 'L', int(k[1:])))
paths = {tuple(x for x in r[3:] if x) for r in rows}

grades, drugs, indels, total = collections.Counter(), collections.defaultdict(collections.Counter), 0, 0
for l in open(resistance_file):
    r = l.rstrip('\n').split('\t')
    if not r[0].isdigit():
        continue
    total += 1
    indels += len(r[1]) != len(r[2])
    m = re.match(r'\s*([1-5])\)', r[6])
    grade = m.group(1) if m else 'none'
    grades[grade] += 1
    drugs[r[3]][grade] += 1

out = {
    'version': VERSION,
    'record': RECORD,
    'lineage': {'total': len(rows), 'paths': len(paths), 'groups': [[k, lineages[k]] for k in order]},
    'resistance': {'total': total, 'indels': indels, 'grades': dict(sorted(grades.items())),
                   'drugs': [[d, dict(sorted(c.items()))] for d, c in sorted(drugs.items(), key=lambda x: -sum(x[1].values()))]},
}
assert sum(n for _, n in out['lineage']['groups']) == len(rows) and sum(grades.values()) == total
pathlib.Path(__file__).resolve().parents[1].joinpath('data/panel.json').write_text(json.dumps(out, indent=1) + '\n')
print(json.dumps(out))
