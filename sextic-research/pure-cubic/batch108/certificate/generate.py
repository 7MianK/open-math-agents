import json
from pathlib import Path
rows=[json.loads(x) for x in Path('seeds.jsonl').read_text().splitlines()]
with Path('instances.gp').open('w') as f:
    for F,A,D,N,factors,_ in rows:
        print(f'row({F},{A},{N},{factors});',file=f)
