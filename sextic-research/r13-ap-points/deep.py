import json,sys
from field_data import ROOT
from covers import run
from concurrent.futures import ThreadPoolExecutor
data=json.loads((ROOT/'fields.json').read_text())['rows'];ids=[int(x) for x in sys.argv[2:]];h=int(sys.argv[1])
with ThreadPoolExecutor(2) as ex,(ROOT/f'deep-{h}-{ids[0]}.jsonl').open('w') as o:
    for r in ex.map(run,[(i,data[i][0],data[i][1],m,h) for i in ids for m in (2,3)]):
        print(json.dumps(r,separators=(',',':')),file=o,flush=True)
        print(r[0],r[2],r[4][:4] if isinstance(r[4],list) else r[4],flush=True)
