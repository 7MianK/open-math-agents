#!/usr/bin/env python3
"""Certify empty cube-coordinate orbits in rational orthogonal rotations."""
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement
from math import gcd, isqrt, lcm
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
I=((1,0,0),(0,1,0),(0,0,1))
NORMS=(5,13,17,19,29,37,41,43,53,61,73,89,97,101,109,113,137,149,157,173,181,193,197,229)
SIEVE_PRIMES=tuple(p for p in range(7,402,3) if all(p%d for d in range(2,isqrt(p)+1)))
LIMIT=65536

def matrix(q):
    a,b,c,d=q
    return ((a*a+b*b-c*c-d*d,2*(b*c-a*d),2*(b*d+a*c)),
            (2*(b*c+a*d),a*a-b*b+c*c-d*d,2*(c*d-a*b)),
            (2*(b*d-a*c),2*(c*d+a*b),a*a-b*b-c*c+d*d))


def mul(left,right,mod):
    return tuple(tuple(sum(left[i][k]*right[k][j] for k in range(3))%mod
                       for j in range(3)) for i in range(3))


def directions():
    seeds=[]
    for n in NORMS:
        candidates=[tuple(reversed(t)) for t in combinations_with_replacement(range(isqrt(n)+1),4)
                    if sum(x*x for x in t)==n]
        # Prefer a genuine three-dimensional rotation; norm 5 gives the plane control.
        seeds.append(max(candidates,key=lambda t:(sum(x!=0 for x in t),len(set(t)),t[0])))
    return tuple(seeds)

@lru_cache(maxsize=None)
def period_matrices(q,p):
    norm=sum(x*x for x in q)
    inv=pow(norm,-1,p)
    step=tuple(tuple(t*inv%p for t in row) for row in matrix(q))
    group=[I]
    while True:
        nxt=mul(group[-1],step,p)
        if nxt==I:
            return group
        group.append(nxt)
        assert len(group)<=2*p+2


def local_classes(point,q,p):
    group=period_matrices(q,p)
    u,v,w=(n%p for n in point)
    cubes={pow(j,3,p) for j in range(p)}
    good=[k for k,T in enumerate(group)
          if all((r[0]*u+r[1]*v+r[2]*w)%p in cubes for r in T)]
    return len(group),good


def combined(period,good,other,local,max_classes):
    common=gcd(period,other)
    buckets={}
    for k in local:
        buckets.setdefault(k%common,[]).append(k)
    size=sum(len(buckets.get(k%common,())) for k in good)
    if size>max_classes:
        return None
    m=other//common
    inv=pow(period//common,-1,m) if m>1 else 0
    new=[k+period*((((j-k)//common)*inv)%m) for k in good for j in buckets.get(k%common,())]
    return lcm(period,other),new


def certify(point,q):
    norm=sum(x*x for x in q)
    period,good=1,[0]
    used=[]
    all_local=[]
    for p in SIEVE_PRIMES:
        if norm%p==0:
            continue
        r,possible=local_classes(point,q,p)
        all_local.append((p,r,set(possible)))
        new=combined(period,good,r,possible,10000)
        if new is None:
            continue
        period,good=new
        used.append(p)
        if not good:
            return dict(primes=used,period=period)
    # The finite test is a fallback if no finite set of congruences emptied the entire orbit.
    survivors=[]
    for k in good:
        val=k+((-LIMIT-k+period-1)//period)*period
        while val<=LIMIT:
            if all(val%r in choices for _,r,choices in all_local):
                survivors.append(val)
            val+=period
    return dict(primes=used,period=period,remaining_classes=len(good),
                bound=LIMIT,bounded_survivors=survivors)


if __name__=='__main__':
    inputs=json.loads((HERE/'basepoints.json').read_text())
    axes=directions()
    certs=[]
    counts=Counter()
    for i,row in enumerate(inputs):
        point=row['P']
        for j,q in enumerate(axes):
            cross=(point[1]*q[3]-point[2]*q[2],point[2]*q[1]-point[0]*q[3],
                   point[0]*q[2]-point[1]*q[1])
            assert any(cross)
            ans=certify(point,q)
            counts['all_integers' if 'bound' not in ans else 'bounded_only']+=1
            if ans.get('bounded_survivors'):
                counts['finite_survivors']+=len(ans['bounded_survivors'])
            certs.append([i,j,ans])
    (HERE/'orbits.json').write_text(json.dumps(dict(quaternions=axes,certificates=certs),
                                                separators=(',',':'))+'\n')
    print(dict(counts),len(certs),max(len(a['primes']) for _,_,a in certs))
