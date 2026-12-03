"""Support-prime cube symbols and joint local cube-coordinate / square-norm descent."""
import json,sys
from math import gcd
from functools import cache
from pathlib import Path
from collections import Counter
from sympy import primerange

@cache
def charts(p,e):
    m=p**e
    cubes={pow(x,3,m) for x in range(m)}
    squares={x*x%m for x in range(m)}
    xy=[(x,1) for x in range(m)]+[(1,y) for y in range(0,m,p)]
    data=[((x**3-195*x*y*y)%m,(3*x*x*y-65*y**3)%m,(x*x+65*y*y)%m) for x,y in xy]
    return cubes,squares,data

@cache
def good(p,e,n,a,b):
    cubes,squares,data=charts(p,e)
    m=p**e
    for s,t,norm in data:
        if n*norm%m not in squares:continue
        u=(a*s-65*b*t)%m;v=(a*t+b*s)%m
        if (u%p or v%p) and u in cubes and v in cubes:return True
    return False

def test(n,fac,a,b):
    for p,e in fac:
        if 260%p and p%3==1:
            assert (a*a+65*b*b)%p==0 and gcd(a*b,p)==1
            if pow(a,(p-1)//3,p)!=1 or pow(b,(p-1)//3,p)!=1:return ['support',p]
    for p,e in tests:
        if n%p:
            m=p**e
            if not good(p,e,n%m,a%m,b%m):return ['auxiliary',p,e]
    return None

tests=[(3,3),(7,1),(13,1),(19,1),(31,1),(37,1),(43,1),(61,1),(2,5)]
tests += [(int(p),1) for p in primerange(67,400) if p%3==1]+[(7,2),(13,2),(19,2),(3,5)]
def main(height):
    src=[json.loads(l) for l in Path(f'bad-support-{height}.jsonl').read_text().splitlines()]
    targets={r[3]:r[4] for r in src}
    live={};counts=Counter()
    data=[json.loads(l) for l in Path(f'classes-{height}.jsonl').read_text().splitlines()]
    assert len(data)==len(targets)
    for n,rows in data:
        fac=targets[n]
        valid=[]
        for m,a,b in rows:
            # conjugation permutes orientations, preserves this test
            if m and (m ^ (len(rows)-1))<m:continue
            fail=test(n,fac,a,b)
            if fail:counts[fail[0]]+=1
            else:valid.append(m)
        if valid:live[n]=valid
    out=[r+[live[r[3]]] for r in src if r[3] in live]
    Path(f'live-{height}.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in out))
    print('endpoints',len(src),'distinct',len(targets),'surviving endpoints',len(out),'distinct',len(live),'exclusions',dict(counts))
if __name__=='__main__':main(sys.argv[1])
