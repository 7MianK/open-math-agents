"""Global Gaussian squareclasses of the three pair sums and simultaneous local conditions."""
from itertools import combinations_with_replacement
from math import prod
from pathlib import Path
from functools import cache
from sympy import factorint,primerange
import json,sys

@cache
def field(p):
    sq={i*i%p for i in range(p)}
    return sq,[x*x%p*x%p for x in range(p)]

def patterns(p,n,k,m):
    sq,cubes=field(p)
    ns=n%p;ks=k%p;ms=m%p; out=set()
    assert ks
    if p%4==1 and ns in sq:out.add(int(ks not in sq))
    ordered=sorted(sq)
    for i,a in enumerate(ordered):
        for b in ordered[i:]:
            e=(ns-a-b)%p
            if e<b or e not in sq or (cubes[a]+cubes[b]+cubes[e])%p!=ms:continue
            us=[(ns-a)%p,(ns-b)%p,(ns-e)%p]
            assert prod(us)%p==ks
            out.add(sum(u not in sq for u in us))
    return out

def valid(f,c,primes):
    n=f*f+c*c;k=c*c*(f**4+f*f*c*c+c**4);m=f**6-2*c**6
    fs=factorint(k)
    primes0=[p for p in fs if p%4==1]
    kernel=prod(p for p,e in fs.items() if e%2);ds=[1]
    for p in primes0:ds += [p*x for x in ds]
    ds=sorted(d for d in ds if d%8==1 and d%3==1 and d%7 in (1,2,4))
    assert kernel in ds
    def code(d):
        return sum(1<<j for j,p in enumerate(primes0) if d%p==0)
    reverse={code(d):d for d in ds}; dk=code(kernel)
    rows=[]
    for i,a in enumerate(ds):
        for b in ds[i:]:
            ee=reverse.get(code(a)^code(b)^dk,0)
            if ee>=b:rows.append((a,b,ee))
    initial=len(rows)
    for p in primes:
        if k%p==0:continue
        allowed=patterns(p,n,k,m)
        sq,_=field(p)
        qr={d:int(d%p not in sq) for d in ds}
        rows=[row for row in rows if sum(qr[d] for d in row) in allowed]
        if not rows:return initial,p,[]
    return initial,None,rows

if __name__=='__main__':
    inp,out=map(Path,sys.argv[1:3]); limit=int(sys.argv[3])
    src=[tuple(map(int,s.split())) for s in inp.read_text().splitlines()]
    ps=list(primerange(5,limit+1));total=0;removed=0;alive=0
    with out.open('w',buffering=1) as fo:
        for f,c in src:
            count,p,rows=valid(f,c,ps);total+=count
            if p:removed+=1
            else:alive+=len(rows)
            print(json.dumps([f,c,count,p,rows],separators=(',',':')),file=fo)
    print('slopes',len(src),'initial unordered squareclass triples',total,'excluded slopes',removed,'remaining slopes',len(src)-removed,'remaining triples',alive)
