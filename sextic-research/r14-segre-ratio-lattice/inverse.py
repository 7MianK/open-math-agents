"""Build a common cubic-residue obstruction for the two factors f^3 ± e^3 of an endpoint difference."""
from build import ROOT,GP,factors,prod
from functools import cache
from itertools import combinations_with_replacement,product
from math import gcd
from sympy import primerange
import json,sys
fac_path=ROOT.parent/'r13-rational-pairs'/'pairs-4000-100000.tsv'
def edges(n):
    seen=set();c=[]
    for line in fac_path.read_text().splitlines():
        s,u,v,d=map(int,line.split())
        g=gcd(u,v); pair=(u//g,v//g)
        if pair in seen:continue
        seen.add(pair);c.append((s,pair[0],pair[1],d,g))
    return sorted(c)[:n]
def alloc(fs):
    p2=fs.get(2,0)
    op=[(1,1)] if not p2 else []
    # If f,e odd then exactly one of the two factors has valuation exactly 1.
    # The other may have arbitrarily high valuation but its class modulo 6 is fixed.
    op.extend([(2,2**((p2-1)%6)),(2**((p2-1)%6),2)])
    rr=[(1,1)]
    for p,e in fs.items():
        if p==2:continue
        v=p**e;rr=[z for a,b in rr for z in [(a*v,b),(a,b*v)]]
    # Both positive coefficients play symmetric roles in the cube tests (signs are cubes).
    return {tuple(sorted((a*g,b*h))) for a,b in op for g,h in rr}
@cache
def get(m,p):
    cub={2*pow(x,3,m)%m for x in range(m)}
    dirs={(pow(x,6,m),1) for x in range(m)}|{(1,pow(x,6,m)) for x in range(0,m,p)}
    return dirs,cub
@cache
def obstruct(a,b,p,m):
    dirs,C=get(m,p)
    return not any((a*r+b*s)%m in C and (a*r-b*s)%m in C and (p==2 or a*r%p or b*s%p) for r,s in dirs)
def test(a,b,fs):
    # The sixth-power factors are coprime at every p, also at 2 because
    # the coefficient with v2=1 has v2(r)=0.
    for p,m in [(3,27),(7,7),(13,13),(19,19),(31,31),(37,37),(43,43),(61,61),(67,67),(73,73),(79,79),(97,97),(103,103),(109,109),(127,127),(139,139),(151,151),(3,729),(7,49),(13,169)]:
        if obstruct(a%m,b%m,p,m):return ['chart',p,m]
    for p in fs:
        if p%3!=1:continue
        t=a if b%p==0 else b
        if pow(t*pow(2,-1,p)%p,(p-1)//3,p)!=1:return ['unit',p]
    return None
def scan(n):
    ed=edges(n);ns=[z[0] for z in ed];fs0=factors(ns)
    plants=[(3,1),(101,65),(18481,289),(1000,37)]
    df=factors([f**6-e**6 for f,e in plants])
    for f,e in plants:
        D=f**6-e**6;fs={p:j%6 for p,j in df[D].items() if j%6}
        a,b=sorted(prod(p**(j%6) for p,j in q.items()) for q in factors([f**3-e**3,f**3+e**3]).values())
        assert (a,b) in alloc(fs) and not test(a,b,fs),(f,e,a,b)
    cnt=0;alive=[];facts={};rs=[]
    for i,j in combinations_with_replacement(range(len(ed)),2):
        h,v=fs0[ns[i]],fs0[ns[j]];fs={p:(h.get(p,0)+v.get(p,0))%6 for p in set(h)|set(v)};fs={p:e for p,e in fs.items() if e};N=prod(p**e for p,e in fs.items())
        if i==j or all(e%2==0 for e in fs.values()):status='square';valid=[]
        elif all(e%3==0 for e in fs.values()):status='cube';valid=[]
        else:
            d=sorted(alloc(fs));cnt+=len(d);valid=[(a,b) for a,b in d if test(a,b,fs) is None]; status='live' if valid else 'joint cubic residues'
        if valid:alive.append([i,j,N,sorted(fs.items()),valid])
        rs.append([i,j,status,len(valid)])
    (ROOT/'inverse-models.json').write_text(json.dumps(dict(edges=ed,outcomes=rs,live=alive),separators=(',',':'))+'\n')
    from collections import Counter
    print('edges',n,'label pairs',cnt,'outcomes',Counter(z[2] for z in rs),'live labels',sum(len(z[-1]) for z in alive),flush=True)
if __name__=='__main__':scan(int(sys.argv[1]))
