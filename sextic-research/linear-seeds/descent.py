#!/usr/bin/env python3
"""Test the split cyclotomic factors, including Gaussian units for composite B."""
import functools
import itertools
import json
import math
import sys
from pathlib import Path

from sympy import factorint, sqrt_mod

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'distinct-ratios'))
from all_scales import allocations, Test

MODULI=[(2,64),(3,81),(7,49),(13,169),(19,19),(31,31),(37,37),(43,43),(61,61),(73,73),
        (97,97),(103,103),(109,109),(127,127),(139,139),(151,151),(157,157),(163,163),
        (181,181),(193,193),(199,199)]


@functools.cache
def gaussian_prime(p):
    r=int(sqrt_mod(-1,p))
    a,b=p,r
    while b*b>p:
        a,b=b,a%b
    y=math.isqrt(p-b*b)
    assert b*b+y*y==p
    return b,y


def ramified(b,c,factors):
    for p in factors:
        if b%p==0 and p>3 and pow(3*c%p,(p-1)//2,p)!=1:
            return False
        if c%p==0:
            z=(1+int(sqrt_mod(-3,p)))*pow(2,-1,p)%p
            assert p%12==1 and (z*z-z+1)%p==0
            if pow((z+1)*b%p,(p-1)//2,p)!=1:
                return False
    return True


def compatible_gaussian(b,c,factors):
    """One choice of orientation for every split prime of b must work at all q|c."""
    split=[(p,factors[p]%6) for p in factors if p!=2 and b%p==0]
    orientations=list(itertools.product([1,-1],repeat=len(split)))
    for q in factors:
        if c%q:continue
        i=int(sqrt_mod(-1,q))
        z=(1+int(sqrt_mod(-3,q)))*pow(2,-1,q)%q
        r=int(sqrt_mod(z,q))
        ri=pow(r,-1,q)
        ss={r,-r%q,ri,-ri%q}
        assert len(ss)==4 and all((s**4-s**2+1)%q==0 for s in ss)
        acc=[i if b%2==0 else 1 for _ in orientations]
        for j,(p,e) in enumerate(split):
            h,k=gaussian_prime(p)
            t=(h+i*k)*pow((h-i*k)%q,-1,q)%q
            for n,orientation in enumerate(orientations):
                acc[n]=acc[n]*pow(t,orientation[j]*e,q)%q
        exponent=(q-1)//6
        permitted={pow((s+i)*pow((s-i)%q,-1,q)%q,exponent,q) for s in ss}
        orientations=[o for o,v in zip(orientations,acc) if pow(v,exponent,q) in permitted]
        if not orientations:return False
    return True


def coefficient_pair(u,v):
    def reduced(n):
        return math.prod(int(p)**(e%6) for p,e in factorint(n).items())
    a,b=u*u,v*v
    return reduced(a+b),reduced(a*a-a*b+b*b)


def run(cases,do_controls=True):
    modtests=[Test(p,m) for p,m in MODULI]
    if do_controls:
        for u,v in itertools.combinations(range(1,34),2):
            if math.gcd(u,v)!=1:continue
            b,c=coefficient_pair(u,v)
            fact=dict(factorint(u**6+v**6))
            assert (b,c) in allocations(fact) and all(t.permits((b,c)) for t in modtests)
            assert ramified(b,c,fact) and compatible_gaussian(b,c,fact)
    output=[]
    for data in cases:
        n=data['normalized_residual']
        factors={int(p):e for p,e in data['factorization'].items()}
        live=[]
        audit=[]
        for b,c in allocations(factors):
            # Square quartic implies u=v, hence n/2 is a rational sixth power.
            if math.isqrt(c)**2==c:
                assert not (factors.get(2,0)%6==1 and all(e%6==0 for p,e in factors.items() if p!=2))
                reason='square_quartic'
            else:
                first=next((m for (_,m),t in zip(MODULI,modtests) if not t.permits((b,c))),None)
                if first:
                    reason=f'modulo_{first}'
                elif not ramified(b,c,factors):
                    reason='ramified'
                elif not compatible_gaussian(b,c,factors):
                    reason='gaussian'
                else:
                    reason='open'
                    live.append([b,c])
            audit.append([b,c,reason])
        output.append(dict(rhs=data['rhs'],bases=data['bases'],residual=n,
                           assignments=audit,surviving_assignments=live))
    return output


if __name__=='__main__':
    points=json.loads((HERE/'first-shell.json').read_text())['locally_soluble']
    print(json.dumps(run(points),indent=2))
