"""Descend on the coprime factors (u²+v²)(u⁴-u²v²+v⁴) of u⁶+v⁶."""
import argparse
from itertools import product
from functools import lru_cache
from math import gcd,prod
from pathlib import Path
import json
from sympy import factorint

def allocations(fac):
    vals=[(1,1)]
    for p,v in fac.items():
        w=p**(v%6)
        if w==1:continue
        if p%4==3:return []
        vals=[(a*w,b) for a,b in vals]+([(a,b*w) for a,b in vals] if p%12==1 else [])
    return vals

class Test:
    def __init__(self,p,m):
        self.m=m
        powers={pow(i,6,m) for i in range(m)}
        images=[frozenset(a*s%m for s in powers) for a in range(m)]
        classes=sorted(set(tuple(sorted(s)) for s in images))
        self.cid=[classes.index(tuple(sorted(s))) for s in images]
        byval=[[i for i,s in enumerate(classes) if v in s] for v in range(m)]
        self.ok=set()
        for u,v in product(range(m),repeat=2):
            if u%p==v%p==0: continue
            a,b=u*u,v*v
            self.ok.update(product(byval[(a+b)%m],byval[(a*a-a*b+b*b)%m]))
    def permits(self,row):return tuple(self.cid[x%self.m] for x in row) in self.ok

def sweep(records):
    live={r:allocations(fac) for r,fac in records.items()}
    for p,m in [(2,64),(3,81),(5,125),(7,49),(13,169),(19,19),(31,31),(37,37),(43,43),(61,61),(73,73),(97,97),(103,103),(109,109),(127,127),(139,139),(151,151),(157,157),(163,163),(181,181),(193,193),(199,199),(7,343),(3,243),(2,256),(31,31**2)]:
        if not any(live.values()):break
        test=Test(p,m)
        live={r:[v for v in vals if test.permits(v)] for r,vals in live.items()}
    return live

def main():
    plants={}
    for u,v in [(1,1),(2,1),(7,5),(23,3),(99,100)]:
        a,b=u*u,v*v
        r=a**3+b**3
        row=tuple(prod(p**(e%6) for p,e in factorint(k).items()) for k in (a+b,a*a-a*b+b*b))
        plants[r]=(dict(factorint(r)),row)
    controlled=sweep({r:f for r,(f,row) in plants.items()})
    for r,(f,row) in plants.items():assert row in controlled[r]
    records={r:dict(zip(ps,es)) for r,ps,es in map(json.loads,Path('factors.jsonl').read_text().splitlines())}
    live=sweep(records)
    counts={k:sum(map(bool,groups)) for k,groups in [('initial',(allocations(f) for f in records.values())),('final',live.values())]}
    ans={k:v for k,v in live.items() if v}
    print(counts,'unresolved',ans)
    Path('all-scales-result.json').write_text(json.dumps({'counts':counts,'survivors':ans},indent=2)+'\n')
if __name__=='__main__':main()
