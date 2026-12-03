#!/usr/bin/env python3
"""Exact checks for the local branches and the geometric-progression obstruction."""
from itertools import product
from math import gcd
import json


def valuation(n,p):
    if not n:
        raise ValueError("valuation of zero")
    k=0
    while n%p==0:
        n//=p
        k+=1
    return k


def hensel_control(p,e,precision=30):
    assert e%p==0
    # D0=-2p makes F0=1. Track a solution modulo p^(k+v_p(6)).
    d=-2*p
    loss=valuation(6,p)
    def residual(d):
        f=1+2*p+d
        return f**6-1-2*p**6-d**6-e**6
    for k in range(5,precision):
        assert residual(d)%p**(k+loss)==0
        candidates=[d+j*p**k for j in range(p)
                    if residual(d+j*p**k)%p**(k+loss+1)==0]
        assert len(candidates)==1
        d=candidates[0]
    assert d%p==0 and (1+2*p+d)%p==1
    return dict(p=p,E=e,D_mod=d%p**precision,precision=precision)


def residue_row(d,c,p):
    twelfth={pow(t,12,p) for t in range(p)}
    rhs={(d*d*x+c*c*y)%p for x,y in product(twelfth,repeat=2) if x or y}
    sixth={pow(t,6,p) for t in range(p)}
    assert rhs.isdisjoint(sixth)
    return dict(D=d,C=c,p=p,rhs=sorted(rhs),sixths=sorted(sixth))


def positive_algebra():
    count=0
    for u in range(1,51):
        for v in range(2,52,2):
            if u%2==0 or gcd(u,v)!=1:
                continue
            l=u*u+v*v
            f=(u+v)*l
            r=f**6-(u**6+v**6)*(u**12+v**12)
            assert r==f**6-sum(x**6 for x in (u**3,u*u*v,u*v*v,v**3))
            assert r%l==0 and (r//l + 6*u**16)%l==0 and gcd(l,r//l)==1
            for p in (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47):
                if (u*v)%p:
                    continue
                power=valuation(u*v,p)
                if p==2 and power==1:
                    continue
                assert valuation(r,p)==power+(p in (2,3))
            count+=1
    return count


def cubic_curve_reductions():
    out={}
    for p in (5,7):
        order=1+sum((y*y-x**3+1)%p==0 for x,y in product(range(p),repeat=2))
        out[p]=order
    assert out=={5:6,7:4}
    assert all((-u**4-6*u*u*v*v+3*v**4)%9 not in {x*x%9 for x in range(9)}
               for u,v in product(range(9),repeat=2) if u%3 or v%3)
    return out


if __name__=='__main__':
    out=dict(
        hensel=[hensel_control(p,e) for p in (2,3,7) for e in (0,p,p*p,42)],
        residual_fourth_class=[residue_row(243,2,13),residue_row(243,32,7)],
        algebra_controls=positive_algebra(),
        mordell_group_orders=cubic_curve_reductions(),
    )
    print(json.dumps(out,indent=2))
