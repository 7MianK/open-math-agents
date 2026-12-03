"""Exact split descents on (u+i v) and (u²+ωv²) with the same integers."""
from functools import lru_cache
from math import gcd,isqrt
from pathlib import Path
from collections import Counter
import json,sys
from sympy import sqrt_mod
from descent import ROOT,corn,allocations
def emul(z,w):
    a,b=z;c,d=w
    return a*c-b*d,a*d+b*c-b*d
def epow(z,n):
    a=(1,0)
    while n:
        if n%2:a=emul(a,z)
        z=emul(z,z);n//=2
    return a
@lru_cache(maxsize=None)
def eisen(p):
    # 4p = s²+3t². Cornacchia on p itself works since
    # every prime 1 mod 3 is x²+3y². Send sqrt(-3) to 1+2ω.
    t=int(sqrt_mod(-3,p));x,y=p,min(t,p-t)
    while y*y>p:x,y=y,x%y
    z=isqrt((p-y*y)//3)
    assert y*y+3*z*z==p,(p,y,z)
    return y+z,2*z
def ereps(fs):
    units=[(1,0),(-1,0),(0,1),(0,-1),(1,1),(-1,-1)]
    v=units
    for p,e in fs:
        a,b=epow(eisen(p),e)
        v=[emul(k,g) for k in v for g in ((a,b),(a-b,-b))]
    return v
@lru_cache(maxsize=None)
def directions(p,e,g):
    m=p**e
    if g:
        from descent import power
        fn=power
    else:fn=epow
    return [(a%m,b%m) for a,b in [fn((x,1),6) for x in range(m)]+[fn((1,y),6) for y in range(0,m,p)]]
@lru_cache(maxsize=None)
def powers(p,e,k):return frozenset(pow(x,k,p**e) for x in range(p**e))
@lru_cache(maxsize=100000)
def images(p,e,a,b,g):
    m=p**e
    if g:
        out=set()
        for r,s in directions(p,e,True):
            u=(a*r-b*s)%m;v=(a*s+b*r)%m
            if u%p==v%p==0:continue
            out.add((u**4-u*u*v*v+v**4)%m)
        return out
    sq=powers(p,e,2);out=set()
    for r,s in directions(p,e,False):
        u=(a*r-b*s)%m;v=(a*s+b*r-b*s)%m
        if u%p==v%p==0:continue
        if u in sq and v in sq:out.add((u+v)%m)
    return out
MODS=[(p,1) for p in (7,13,19,31,37,43,61,67,73,79,97,103,109,127,139,151,157,163,181,193,199,211,223,229,241)]
MODS+=[(2,5),(3,3),(2,7),(13,2),(7,2),(19,2),(3,6),(7,3),(13,3),(31,2),(37,2)]
def test(alpha,B,g):
    a,b=alpha
    for p,e in MODS:
        m=p**e;target={B*h%m for h in powers(p,e,6)}
        if images(p,e,a%m,b%m,g).isdisjoint(target):return [p,e]
    return None
def main(label):
    ds={tuple(r['target']):r for l in (ROOT/f'descent-{label}.jsonl').read_text().splitlines() if (r:=json.loads(l))}
    counts=Counter();res=[]
    with (ROOT/f'joint-{label}.jsonl').open('w') as fp:
        for line in (ROOT/f'factor-split-{label}.jsonl').read_text().splitlines():
            tgt,rows=json.loads(line);fac=[(p,e%6) for p,e in ds[tuple(tgt)]['fac'] if e%6];allrows=[]
            for A,B,result in rows:
                if result is not None:continue
                ga=[[a,b,test((a,b),B,True)] for a,b in allocations([(p,e) for p,e in fac if A%p==0])]
                ee=[[a,b,test((a,b),A,False)] for a,b in ereps([(p,e) for p,e in fac if B%p==0])]
                allrows.append([A,B,ga,ee])
            if not allrows:continue
            fp.write(json.dumps([tgt,allrows],separators=(',',':'))+'\n')
            keep=[(A,B) for A,B,ga,ee in allrows if any(r is None for _,_,r in ga) and any(r is None for _,_,r in ee)]
            if tgt[0]<0:assert keep,tgt;continue
            counts['tested']+=1;counts['allocations']+=len(allrows)
            if keep:res.append((tgt,keep))
    print(counts,'surviving targets',len(res),'first',res[:5])
if __name__=='__main__':main(sys.argv[1])
