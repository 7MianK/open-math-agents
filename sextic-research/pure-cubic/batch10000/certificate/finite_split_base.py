"""Independent direct enumeration in the three residue fields at each split prime."""
from functools import cache
from itertools import product
from math import gcd
from pathlib import Path
import json

TARGETS={65:(136012174915681,[73,317,5877540941]),
         4097:(454963015536878521,[37,733,853,19666241317])}
TESTS={65:[19,43,79,139,211],4097:[19,103,109,127,151,163,199,211,37]}

@cache
def power_cosets(p):
    power6={pow(a,6,p) for a in range(1,p)}
    return {t:min(t*s%p for s in power6) for t in range(p)}, power6|{0}

def evaluate(f,r,p):
    return (f[0]+r*(f[1]+r*f[2]))%p

@cache
def affine_patterns(D,N,p,marked_root):
    roots=[i for i in range(p) if (i**3-D)%p==0]
    assert len(roots)==3
    coset,six=power_cosets(p)
    rhs={N*s%p for s in six}
    seen=set()
    for u,v in product(range(p),repeat=2):
        if u==v==0 or (pow(u,6,p)+D*pow(v,6,p))%p not in rhs:continue
        alpha=[(u*u+r*v*v)%p for r in roots]
        if marked_root is not None and alpha[roots.index(marked_root)]!=0:continue
        seen.add(tuple(coset[t] for t in alpha))
    return roots,seen

def update(D,N,p,primes,roots,polys,twists):
    marked_root=roots[primes.index(p)] if p in primes else None
    rlist,patterns=affine_patterns(D,N,p,marked_root)
    coset,_=power_cosets(p)
    values=[[evaluate(f,r,p) for r in rlist] for f in polys]
    # A zero generator can have arbitrary nonzero valuation. Omit that place
    # unless it is the designated norm divisor where alpha is also zero.
    if any(values[i][h]==0 and (i!=0 or r!=marked_root)
           for i in range(4) for h,r in enumerate(rlist)):
        return twists
    kept=[]
    for t in twists:
        targets=[]
        for h in range(3):
            a=values[0][h]
            for k,j in enumerate(t,1):
                a=a*pow(values[k][h],j,p)%p
            targets.append(coset[a])
        if any(all(a==0 or a==b for a,b in zip(row,targets)) for row in patterns):
            kept.append(t)
    return kept

def main():
    rows=Path(__file__).with_name("generators.jsonl").read_text().splitlines()
    assert len(rows)==4
    for line in rows:
        D,N,h,div,generators,unit,ideals=json.loads(line)
        assert div==[gcd(6,n) for n in h]==[6,3]
        is_target=N==TARGETS[D][0]
        primes=TARGETS[D][1] if is_target else ([19,2459] if D==65 else [50753])
        if not is_target:
            assert N==6**6+D
        assert len(ideals)==(15 if is_target and D==4097 else 1)
        live=[list(product(range(div[0]),range(div[1]),range(6))) for row in ideals]
        print("D =",D,"N =",N,"initial classes",sum(map(len,live)))
        for p in TESTS[D]:
            if N%p==0 and p not in primes:raise ValueError(p)
            for i,(roots,delta) in enumerate(ideals):
                if live[i]:
                    live[i]=update(D,N,p,primes,roots,[delta,*generators,unit],live[i])
            print(" p =",p,"survivors",sum(map(len,live)))
        if is_target:
            assert not any(live)
        else:
            assert any((0,0,0) in s for s in live)
            assert ideals[0][1]==[36,1,0]
            print(" planted point (6,1,1) survived in the trivial twist")
if __name__=="__main__":main()
