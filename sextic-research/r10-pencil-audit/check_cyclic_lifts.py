"""Verify local Frobenius choices and enumerate the 437-seed conductor supports."""
from collections import Counter
import json
from pathlib import Path

source = Path(__file__).resolve().parent.parent / 'ternary-brauer-r8' / 'factors.jsonl'
seeds = [json.loads(line) for line in source.read_text().splitlines()]

def f8prod(a, b):
    # F2[x]/(x^3+x+1)
    result = 0
    while b:
        if b & 1:
            result ^= a
        b >>= 1
        a <<= 1
        if a & 8:
            a ^= 11
    return result

def f8pow(a, n):
    result = 1
    for _ in range(n):
        result = f8prod(result, a)
    return result

def trace(a):
    return a ^ f8pow(a, 2) ^ f8pow(a, 4)

traces = [(a,trace(f8pow(a,6))) for a in range(1,8) if trace(a)==0]
assert len(traces)==3 and all(t==1 for a,t in traces)
print('nonzero F8 trace-zero elements and traces of their sixth powers',traces)
counts=Counter()
exceptional=[]
for i,(n,ps,es) in enumerate(seeds):
    e=dict(zip(ps,es,strict=True))
    if e.get(2,0)%6!=1:
        continue
    tame=[p for p in ps if p%3==1 and e[p]%6 in (2,4)]
    counts[len(tame)]+=1
    if tame:
        assert len(tame)==1
        p=tame[0]
        # The cubic character at p is nontrivial on 2 precisely when 2 is a noncube.
        wild=pow(2,(p-1)//3,p)!=1
        conductor=(9 if wild else 1)*p
        v3=e.get(3,0)
        assert wild and v3%6 not in (1,5)
        exceptional.append((i,n,p,conductor,v3))
assert counts=={0:112,1:2}
assert [r[0] for r in exceptional]==[31,173]
print('seeds with v2(N)=1 modulo 6 by number of tame candidates',dict(counts))
print('row, N, tame prime, conductor forced by splitting of 2, v3(N)')
for row in exceptional:
    print(*row)
print('every cyclic cubic excluded in all 114 rows')
