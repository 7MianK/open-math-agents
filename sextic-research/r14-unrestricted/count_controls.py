"""Independently check high-RHS partition counters by direct modular substitution."""
from bisect import bisect_left
from math import prod
from pathlib import Path
import re

ROOT=Path(__file__).resolve().parent
PRIMES=(2,3,7)
PARTITIONS=((7,), (1,6), (2,5), (4,3), (1,2,4))


def counts(f):
    reduced=f
    for p in PRIMES:
        while reduced%p==0:reduced//=p
    target=reduced**6
    parts={}
    for mask in range(1,8):
        active=[p for j,p in enumerate(PRIMES) if mask&(1<<j)]
        step=prod(p for p in PRIMES if p not in active)
        tests=[(p**6, pow(reduced,6,p**6)) for p in active]
        parts[mask]=[x**6 for x in range(step,reduced,step)
                     if all(pow(x,6,m)==a for m,a in tests)]
    result=[]
    for masks in PARTITIONS:
        lists=sorted((parts[k] for k in masks),key=len)
        if len(lists)==1:n=len(lists[0])
        if len(lists)==2:n=sum(bisect_left(lists[1],target-i) for i in lists[0])
        if len(lists)==3:n=sum(bisect_left(lists[2],target-i-j)
                              for i in lists[0] for j in lists[1] if i+j<target)
        result.append(n)
    return result


if __name__=='__main__':
    wanted={999983,999999,1000000,1000001,1000003,1000037,1010029,
            1022222,1038731,1049999,1050000,1050001,1061021,
            1079153,1089997,1099987,1100000}
    found={}
    for p in (ROOT/'logs').glob('*.txt'):
        for line in p.open():
            f=int(line.split(' ',1)[0][2:])
            if f in wanted:
                assert f not in found
                out=list(map(int,line.split(' partitions ')[1].split()))
                assert len(out)==5
                found[f]=out
    assert set(found)==wanted
    for f in sorted(wanted):
        observed=counts(f)
        assert observed==found[f]
        print(f,*observed)
