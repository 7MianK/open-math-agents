"""Independent finite verifier for the 444 primitive four-base shapes of height at most 9."""
import itertools
import math
from pathlib import Path
from sympy import factorint

def forms(x, y):
    return x-y, x+y, x*x+x*y+y*y, x*x-x*y+y*y

def valuation_or_wild(n, p):
    for i in range(7):
        if n % p: return (i % 6,)
        n //= p
    return tuple(range(6))

# Every locally primitive pair, after unit scaling, is (r,1) or (1,r).
# Multiplying by a unit cannot change the four valuations. If a form vanishes
# modulo p^7, over-approximate its sixth-free valuation by every class mod 6.
def exceptional_allocations(p):
    options = set()
    for r in range(p**7):
        for x,y in ((1,r),(r,1)):
            options.update(itertools.product(*(valuation_or_wild(n,p) for n in forms(x,y))))
    return {v:[row for row in sorted(options) if sum(row)%6==v] for v in range(6)}

special={p:exceptional_allocations(p) for p in (2,3)}

def coeffs(k):
    parts = {2:0,3:0,**factorint(k)}
    result={(1,1,1,1)}
    for p,exp in parts.items():
        v=exp%6
        if p in special:
            rows=special[p][v]
        else:
            # At most one form vanishes. Both quadratic factors' nontrivial
            # cube roots are unavailable in F_p when p = 2 (mod 3).
            rows={tuple(v if i==j else 0 for i in range(4))
                  for j in range(4 if p%3==1 else 2)}
        result={tuple(int(a*p**b) for a,b in zip(row,extra))
                for row in result for extra in rows}
    return result

class FiniteTest:
    # Instead of a bitset on pairs, canonicalize each possible coefficient by
    # the complete image {a*z^6}, then enumerate all achievable class tuples.
    def __init__(self,p,m):
        self.m=m
        images=[tuple(sorted({a*pow(t,6,m)%m for t in range(m)})) for a in range(m)]
        ids={s:i for i,s in enumerate(sorted(set(images)))}
        self.cid=[ids[s] for s in images]
        allowed=[tuple(i for s,i in ids.items() if y in s) for y in range(m)]
        self.ok=set()
        for x,y in itertools.product(range(m),repeat=2):
            if x%p or y%p:
                self.ok.update(itertools.product(*(allowed[v%m] for v in forms(x,y))))
    def passes(self,c):
        return tuple(self.cid[n%self.m] for n in c) in self.ok

if __name__=='__main__':
    import argparse,json
    parser=argparse.ArgumentParser()
    parser.add_argument('--compare', type=Path)
    args=parser.parse_args()
    shapes = {s:sum(x**6 for x in s) for s in itertools.combinations_with_replacement(range(1,10),4)
              if math.gcd(*s)==1}
    live={k:coeffs(k) for k in set(shapes.values())}
    # Positive controls before and after all local filters, using exact
    # integers. Include primes of exceptional and nonexceptional splitting,
    # both types of normalization, and high p-adic valuations.
    fixtures=list(itertools.combinations(range(1,34),2))+[(1,2**9+1),(1,3**8-1),(3,3*(2**8+1))]
    plants=set()
    for e,f in fixtures:
        g=math.gcd(e,f)
        row=tuple(int(math.prod(p**(v%6) for p,v in factorint(n).items()))
                  for n in forms(f//g,e//g))
        assert row in coeffs(f**6-e**6)
        plants.add(row)
    for p,m in [(2,64),(3,81),(7,7),(13,13),(19,19),(31,31),(37,37),(43,43)]:
        test=FiniteTest(p,m)
        assert all(test.passes(c) for c in plants)
        live={k:{c for c in rows if test.passes(c)} for k,rows in live.items()}
        print(m,len(shapes),sum(map(len,live.values())),flush=True)
    assert all(rows and all(c[2:]==(1,3) or c[2:]==(3,1) for c in rows) for rows in live.values())
    print('positive controls:',len(plants),'primitive sixth-free factor quadruples')
    if args.compare:
        raw=[json.loads(s) for s in args.compare.read_text().splitlines()]
        assert {tuple(d['shape']) for d in raw}==set(shapes)
        for d in raw:
            assert {tuple(c) for c in d['remaining']}==live[shapes[tuple(d['shape'])]]
        print('all survivor sets identical to supplied artifact')
