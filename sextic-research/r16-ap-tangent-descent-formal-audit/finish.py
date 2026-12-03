"""Direct tuple-space image of all 27 global generators, without choosing a quotient basis."""
from ast import literal_eval
from pathlib import Path
import json
root=Path(__file__).resolve().parent
rows=[literal_eval(s) for s in (root/'characters.txt').read_text().splitlines()]
assert [r[0] for r in rows]==[2,3,7,17,19,193]
width=8
cols=[sum(row[1][i]<<(j*width) for j,row in enumerate(rows)) for i in range(27)]
span={0}
for c in cols:
    span |= {v^c for v in span}
out={'simultaneous_images':len(span),'restrictions':[]}
for j,row in enumerate(rows):
    span={c for c in span if (c>>(width*j))%256 in row[2]}
    out['restrictions'].append([row[0],len(row[2]),len(span)])
assert not span
(root/'final.json').write_text(json.dumps(out)+'\n')
print(out)
