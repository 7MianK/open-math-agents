"""Descend both positive/signed residual elliptic images on the a=b=1 fixed-sum sextic."""
import json
import sys
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
from math import prod,gcd
H=Path(__file__).resolve().parent
sys.path.insert(0,str(H.parent))
from sieve import run
from ramified import prime

def inputs():
    fs=[H.parent.parent/'r10-balanced-sums'/n for n in ('extended.jsonl','candidates.jsonl')]
    rows=[]
    for f in fs:
        for line in f.read_text().splitlines():
            A,B,raw,ok,*rest=json.loads(line)
            if not ok:continue
            assert gcd(A,B)==1 and raw==(A+B)**6-A**6-B**6 and raw%42**6==0
            bits,ps,es=rest
            assert prod(p**e for p,e in zip(ps,es))==raw
            rows.append((A,B,raw//42**6,list(zip(ps,es))))
    return sorted(set((a,b,n,tuple(pairs)) for a,b,n,pairs in rows),key=lambda row:sum(row[:2]))

def test(row):
    A,B,n,pairs=row
    target=H/f'{A}-{B}.json'
    if target.exists():return A,B,'cached'
    try:
        r=run(1,1,n,400)
        live=set(map(tuple,r['remaining']))
        local=[]
        if live:
            for p,e in pairs:
                if p<=3 or 33%p==0 or not e%6:continue
                try:v=prime(r,p)
                except (AssertionError,ArithmeticError):continue
                live.intersection_update(map(tuple,v['allowed']));local.append(v)
                if not live:break
        r.update(A=A,B=B,remaining_ramified=sorted(live),ramified=local)
        target.write_text(json.dumps(r,separators=(',',':'))+'\n')
        return A,B,n,dict(sizes=[len(c['covers']) for c in r['curves']],good=[k['p'] for k in r['used']],ram=[k['p'] for k in local],remaining=sorted(live))
    except Exception as e:
        return A,B,n,repr(e)

if __name__=='__main__':
    rows=inputs()
    print('total',len(rows),flush=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs=[pool.submit(test,r) for r in rows]
        for job in as_completed(jobs):print(job.result(),flush=True)
