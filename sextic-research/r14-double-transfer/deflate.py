"""Remove fixed p-adic contents after each projective parameter chart substitution."""
from lift_local import valuation,param,square
from transfer import ROOT
from functools import reduce
from math import gcd
import json,sys
def change(F,r,p):
    a=[]
    for c in reversed(F):
        a=[c+(r*a[0] if a else 0)]+[p*a[i-1]+(r*a[i] if i<len(a) else 0) for i in range(1,len(a)+1)]
    return a
def transform(P,r,p):
    q=[change(f,r,p) for f in P]
    g=reduce(gcd,(abs(a) for f in q for a in f))
    assert g
    return [[v//g for v in f] for f in q]
def inspect(n,p,maxdepth=9):
    polys=dict(map(json.loads,(ROOT/'segre-indices.jsonl').read_text().splitlines()))[n]
    deg=max(map(len,polys))-1
    polys=[f+[0]*(deg+1-len(f)) for f in polys]
    records=[]
    def visit(P,s,k,c):
        # P(x) represents the coordinates at s+p^k x after removing common content.
        st=param(p,k,s,c)
        if not st:return True
        if k>maxdepth:records.append(['uncertain',s,k,c]);return False
        # Test the p possibilities for the next local digit of x.
        for j in range(p):
            u=s+p**k*j;kt=k+1
            if param(p,kt,u,c)==0:continue
            # Congruent x=j mod p; for odd p valuations known here are zero.
            si=square(p,p,1,P,j)
            if not si:continue
            # After substituting, constant terms modulo p^2, or modulo 8, may all be fixed.
            q=transform(P,j,p);Q=8 if p==2 else p
            if all(all(a%Q==0 for a in f[1:]) for f in q):
                vs=[f[0]%Q for f in q]
                if all(v%p for v in vs):
                    sy=all((v*pow(vs[0],-1,Q))%Q in {t*t%Q for t in range(Q)} for v in vs)
                    if not sy:continue
                    if param(p,kt,u,c)==1:records.append(['open',u,kt,c]);return False
            if not visit(q,u,kt,c):return False
        return True
    for c in [0,1]:
        orig=polys if c==0 else [f[::-1] for f in polys]
        for r in (range(p) if c==0 else [0]):
            if not param(p,1,r,c):continue
            if not visit(transform(orig,r,p),r,1,c):return records
    return ['empty']
if __name__=='__main__':
 n,p=map(int,sys.argv[1:3]);print(n,p,inspect(n,p))
