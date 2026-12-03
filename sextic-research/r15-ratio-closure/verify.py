"""Replay exact tails, the source positive control, and an independent small-box sieve."""
import json
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import gcd
from random import Random
from closure import ROOT,blocks,factor
from maximal import solve
from recover import recover,root6
from sources import mask

def direct(rows,nt=5):
    out=set();g={}
    for i,(a,b,m,_) in enumerate(rows):g.setdefault(factor(b)[-1],[]).append(i)
    for (p,e),ii in g.items():
        mod=p**6
        unit={i:pow(rows[i][0]*pow(rows[i][1]//p**e,-1,mod),6,mod) for i in ii}
        for k in range(2,nt+1):
            for tup in combinations_with_replacement(ii,k):
                if sum(unit[i] for i in tup)%mod:continue
                m=0
                for i in tup:
                    if m&rows[i][2]:break
                    m|=rows[i][2]
                else:
                    if k<nt or m==7:out.add((p,e,tup,m))
    return out


def run():
    # Explicit rational planted five-term modular layers over 5, using CRT.
    rng=Random(1515);toy=[]
    for j in range(14):
        m=j%8
        b=5
        if j<2:
            # 1 and sqrt(-1) in (Z/5^6)^* give opposite sixth powers.
            a=[1,1068][j]
            if j==1:
                a=next(a for a in range(5**6) if (a*a+1)%5**6==0)
        else:a=rng.randrange(1,5**6)
        if a%5==0:a+=1
        toy.append([a,b,m,0])
    aa,b=solve(toy);assert set(aa)==direct(toy) and any(len(q[2])==2 for q in aa)
    F=859375;A=(237006,340802,545160,616098,670062,695919,698376)
    assert sum(a**6 for a in A)==F**6
    true=tuple(sorted(Q(a,F) for a in A))
    rows=[(*r.as_integer_ratio(),mask(*r.as_integer_ratio()),0) for r in true]
    _,h,_=blocks(rows,7)
    assert set(h)==direct(rows,7)
    cn,ans,_=recover(rows,h,nt=7);assert ans=={true}
    rows=json.load((ROOT/'connected.json').open())
    hits=json.load((ROOT/'connected-top.json').open())
    assert len(rows)==162123 and len(hits)==30
    tails=[]
    for p,e,ids,m in hits:
        ar=[Q(*rows[i][:2]) for i in ids];S=1-sum(r**6 for r in ar)
        if len(ids)==4:
            assert S<=0 or root6(S.numerator) is None or root6(S.denominator) is None
            continue
        assert len(ids)==3 and S>0 and S.denominator%43
        n=S.numerator*pow(S.denominator,-1,43)%43
        sixth={pow(a,6,43) for a in range(43)}
        assert n not in {(a+b)%43 for a in sixth for b in sixth}
        assert (-1)%43 not in sixth
        tails.append(dict(ratios=list(map(str,ar)),remaining=str(S),prime=43,residue=n))
    assert len(tails)==1
    cn,an,free=recover(rows,hits)
    assert not an and not free
    core=json.load((ROOT/'ratios.json').open())
    gg,ca,ct=blocks(core)
    ca2,_=solve(core)
    assert set(ca)==set(ca2)
    return dict(toy_layers=len(aa),direct_source_ratios=len(core),direct_top_layers=len(ca),
                catalogue_control=dict(F=F,bases=A,ratios=list(map(str,true)),top_prime=11,rest=3),
                full=dict(candidates=len(rows),layers=len(hits),counts=dict(cn)),unrestricted_two_term_tail=tails)

if __name__=='__main__':print(json.dumps(run(),indent=2))
