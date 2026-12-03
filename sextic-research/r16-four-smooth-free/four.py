"""Exact representations by at most four (2,3,7)-smooth positive sixth powers."""
from bisect import bisect_right
from itertools import product
from collections import defaultdict,Counter
from functools import cache
from math import gcd
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'r16-smooth-targets'))
from search import Engine,PS

class Four:
    def __init__(self,bound):
        self.engine=Engine(bound)
        self.ones=[(s,self.engine.values[s]) for s in sorted(self.engine.singleton)]
        self.lookups=Counter()
        self.filters={2:[],3:[],4:[]}
        for m in [13,19,31,37,43,61,67,73,79,109]:
            h={x%m for x in self.engine.s}
            sums={0}
            for k in range(1,5):
                sums={(v+w)%m for v in sums for w in h}
                if k>=2 and len(sums)<m:self.filters[k].append((m,sums))
        self.queries=Counter()
    def solve(self,S,k=4):
        self.queries[k]+=1
        if S<k:return []
        if k==2:return self.engine.pair(S)
        for p,good in self.filters[k]:
            if S%p not in good:return []
        # floor(v_p(S)/6) is the p-adic valuation of the common base gcd.
        g=1;T=S
        for p in PS:
            p6=p**6
            while T%p6==0:T//=p6;g*=p
        counts=[T%mod for mod in [7,9,8]]
        if min(counts)<1 or max(counts)>k:return []
        pools=[]
        for j,(p,c) in enumerate(zip(PS,counts)):
            if c==1:pools.append(self.engine.unit[j].get(T%p**6,()))
        if pools:
            pool=min(pools,key=len)
            # Each pool entry starts with the sixth power and base.
        elif sum(k-n for n in counts)<k:
            pool=[(1,1)]
        else:
            assert 3*(k-2)<2*k
            pool=self.ones
        out=[]
        for entry in pool:
            s,x=entry[:2]
            if s>T-(k-1):break
            if any((cnt==k and x%p==0) or (cnt==1 and x%p and (T-s)%p**6) for p,cnt in zip(PS,counts)):continue
            for row in self.solve(T-s,k-1):
                xs=(g*x,*(g*z for z in row))
                assert sum(z**6 for z in xs)==S
                out.append(xs)
        return out

def allowed(F,X):
    return all(X%p==0 or (pow(X,6,p**6)-pow(F,6,p**6))%p**6==0 for p in PS)

if __name__=='__main__':
    from itertools import combinations_with_replacement
    E=Four(100)
    models=defaultdict(set)
    for xs in combinations_with_replacement(E.engine.x,4):
        t=sum(x**6 for x in xs)
        if t<=100**6:models[t].add(xs)
    for t,xs in models.items():
        y={tuple(sorted(r)) for r in E.solve(t)}
        assert y==xs,(t,xs,y)
    print("independent four-summand positive targets",len(models))
