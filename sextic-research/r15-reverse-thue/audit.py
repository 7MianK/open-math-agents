"""Independent integer-only window search and separate positive triple recovery."""
from bisect import bisect_right
from collections import defaultdict
from math import gcd
from pathlib import Path
import json
from uniform import root,ROOT

def audit(row):
    q,H=row['q'],row['H'];P=1250000
    A0=row['nonconvergent_A_bound'];L=3*H**6
    step=42 if q==2 else 21
    # A rational lower bound approximates beta. Integer comparisons verify the floor.
    T=10**18;c=root(q*T**6,6)
    lo=max(1,root((P**6-L)//q,6)-1) if P**6>L else 1
    candidates=set();scanned=0
    for a in range((lo+step-1)//step*step,A0+1,step):
        s=q*a**6;f=c*a//T
        while (f+1)**6<=s:f+=1
        assert f**6<=s<(f+1)**6
        f=max(f+1,P+1)
        while (n:=f**6-s)<=L:
            scanned+=1
            if gcd(f,42)==1:candidates.add((f,a,n))
            f+=1
    expanded=0
    for f,a,n,g,m in row['upper_convergents']:
        assert n==f**6-q*a**6 and g**6*n<=L<(g+1)**6*n
        for t in range(1,g+1):
            if t*a>A0 and t*f>P:
                assert t**6*n<=L;expanded+=1
                if gcd(t*f,42)==1 and t*a%step==0:candidates.add((t*f,t*a,t**6*n))
    p6=7**6
    ys=[v**6 for v in range(1,H//7+1)]
    yy=set(ys)
    denom=defaultdict(list)
    for u in range(1,H+1):
        if u%7:denom[pow(u,6,p6)].append(u**6)
    pivots=0;tests=0
    for f,a,n in candidates:
        for u in denom[pow(f,6,p6)]:
            if u>=n:continue
            r,res=divmod(n-u,p6);assert not res
            pivots+=1
            for v in ys[:bisect_right(ys,r//2)]:
                tests+=1
                if r-v in yy:raise AssertionError(('WITNESS',q,f,a,u,v,r-v))
    # The two algorithms count the same eligible pairs but recover triples separately.
    log=(ROOT/f'window{q}.txt').read_text().split()
    assert int(log[log.index('primitive_local')+1])==len(candidates)
    assert int(log[log.index('narrow')+1])==scanned
    assert int(log[log.index('extra')+1])==expanded
    return dict(q=q,candidates=len(candidates),unique_7_unit_pivots=pivots,integer_pair_lookups=tests,
                largest_candidate_F=max(f for f,a,n in candidates),hits=0)

if __name__=='__main__':
    print(json.dumps([audit(r) for r in json.loads((ROOT/'uniform-100000.json').read_text())],indent=2))
