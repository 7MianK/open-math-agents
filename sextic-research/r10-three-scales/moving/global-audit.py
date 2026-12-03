"""Verify counts, disjointness and the catalogue interpretation of the two global exclusions."""
from pathlib import Path
import json
from parity import inputs,ROOT
from collections import Counter

def rows(name):return json.loads((ROOT/name).read_text())
def records(name):return list(map(json.loads,(ROOT/name).read_text().splitlines()))
data={tuple(r[:5]):r for r in inputs()}
local={tuple(r) for r in rows('whole-remaining.json')}
parity={tuple(r[:5]):r for r in rows('parity.json')}
assert set(parity)<=local and len(parity)==322 and all(r[6] for r in parity.values())
ranks={r[0]:r[1:] for r in records('parity-ranks.jsonl')}
assert set(ranks)=={abs(r[5]) for r in parity.values()}
low={key for key,r in parity.items() if ranks[abs(r[5])]==[1,1,1]}
cover={key for key,r in parity.items() if ranks[abs(r[5])]!=[1,1,1]}
covers={r[0]:r for r in records('parity-covers.jsonl')}
assert set(covers)=={abs(parity[k][5]) for k in cover}
extra={tuple(r[:5]):r[-1] for r in rows('selmer-excluded.json')}
assert set(extra)<=cover and not set(extra)&low
for key,cuts in extra.items():
    dim=len(covers[abs(parity[key][5])][2]); active=set(range(2**dim))
    for q,a in cuts:active.intersection_update(a)
    assert not active
closed=low|set(extra)
assert len(low)==118 and len(extra)==90 and len(local-closed)==1116
for i,side,e,f,sign in closed:assert (i,1-side,f,e,sign) in closed
print('everywhere locally soluble oriented inputs',len(local))
print('whole seeded cyclic subgroup excluded',len(parity))
print('all global points excluded: rank-one',len(low),'additional Selmer',len(extra),'total',len(closed))
print('symmetric orientation pairs',len(closed)//2,'without global exclusion',len(local-closed))
