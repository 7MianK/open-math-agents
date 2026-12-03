#!/usr/bin/env python3
"""Independent local audit with Fermat coordinates and the rational two-torsion Kummer characters."""
from pathlib import Path
import json
from fractions import Fraction
from sympy import Poly, symbols, sqrt_mod, nthroot_mod
ROOT=Path(__file__).resolve().parent
N=131944506981915861938433

def value(poly,t,p):
    return sum(c*pow(t,i,p) for i,c in enumerate(poly))%p
def roots3(a,p):
    if a%p==0:return [0]
    if p%3==2:return [pow(a,pow(3,-1,p-1),p)]
    return [int(x) for x in nthroot_mod(a%p,3,p,all_roots=True)]
def square_root(a,p):
    if p%4==3:
        z=pow(a,(p+1)//4,p)
        return z if (z*z-a)%p==0 else None
    r=sqrt_mod(a,p)
    return None if r is None else int(r)
def parity(x,p):
    assert x%p!=0
    return 0 if pow(x%p,(p-1)//2,p)==1 else 1
def signature(P,p,roots):
    if P is None:return 0
    X,Y=P
    return sum(parity(X-e if X!=e else 3*e*e,p)<<i for i,e in enumerate(roots))
def specialization(quart,A,B,p,hint):
    if hint is None:
        for t in range(2000):
            y=square_root(value(quart,t,p),p)
            if y:break
        else:raise ValueError('no admissible specialization',p)
    else:t,y=hint
    assert y%p and (y*y-value(quart,t,p))%p==0
    return (value(A,t,p)*pow(y,-2,p)%p,value(B,t,p)*pow(y,-3,p)%p)
def viable_points(N,d,a,b,h,p):
    scale=b*pow(h,-1,p)%p
    s=a*pow(b,-1,p)%p
    if N%p==0:
        delta=square_root(-s*s-2,p)
        if delta is None:uv=[]
        else:
            us={(s+v)*pow(2,-1,p)%p for v in (delta,-delta)}
            uv=[(x,y) for u in us for x in roots3(u,p) for y in roots3(s-u,p)]
        at_inf=False
    else:
        sixth={N*pow(t,6,p)%p for t in range(p)}
        cubic={}
        for x in range(p):cubic.setdefault(pow(x,3,p),[]).append(x)
        uv=[(x,y) for u,xs in cubic.items() for x in xs for y in cubic.get((s-u)%p,())
            if (1+x**6+y**6)%p in sixth]
        at_inf=2%p in sixth
    points=set()
    for x,y in uv:
        u=x*scale%p;v=y*scale%p
        assert (u**3+v**3-d)%p==0
        inv=pow((u+v)%p,-1,p)
        points.add((12*d*inv%p,36*d*(u-v)*inv%p))
    if at_inf:
        for e in roots3(-1,p):
            points.add(None if (1+e)%p==0 else (0,36*d*(1-e)*pow(1+e,-1,p)%p))
    assert all(P is None or (P[1]**2-P[0]**3+432*d*d)%p==0 for P in points)
    return points

def local(N,r,p,hints):
    d,a,b,h=(r[x] for x in ('d','a','b','h'))
    assert (6*d*a*b*h)%p!=0
    roots=roots3(432*d*d,p)
    coeff=[]
    for i,(quart,A,B) in enumerate(r['basis']):
        P=specialization(quart,A,B,p,None if hints is None else hints[i])
        assert (P[1]**2-P[0]**3+432*d*d)%p==0
        coeff.append(signature(P,p,roots))
    vs={signature(P,p,roots) for P in viable_points(N,d,a,b,h,p)}
    masks=[0]
    for bit in coeff:masks.extend([v^bit for v in masks])
    return [i for i,v in enumerate(masks) if v in vs]

def verify_coefficients(r):
    x=symbols('x')
    for coeffs in r['basis']:
        H,A,B=[Poly.from_list(cs[::-1],x) for cs in coeffs]
        assert (B**2-A**3+432*r['d']**2*H**3).is_zero
def check(r):
    verify_coefficients(r)
    masks=set(range(1<<len(r['basis'])))
    for used in r['used']:
        actual=local(N,r,used['p'],used['specializations'])
        assert actual==used['local_classes'], (r['a'],used['p'],actual,used['local_classes'])
        masks.intersection_update(actual)
        assert sorted(masks)==used['remaining']
    assert sorted(masks)==r['remaining']
    ramified=[]
    for p in (103,13033379,32762407735103):
        if not masks:break
        if (6*r['d']*r['a']*r['b']*r['h'])%p==0:continue
        ok=local(N,r,p,None)
        masks.intersection_update(ok)
        ramified.append(dict(p=p,allowed=ok,remaining=sorted(masks)))
    return sorted(masks),ramified
def control():
    from selmer_sieve import covers
    # A concrete positive rational lift x=1/3,y=1/2,W=6 is known globally.
    r=dict(d=35,a=35,b=216,h=36,basis=covers(35))
    m=6**6+3**6+2**6
    assert Fraction(m,1)/(1+Fraction(1,3)**6+Fraction(1,2)**6)==6**6
    masks=set(range(1<<len(r['basis'])))
    for p in (11,13,17,19,29,31,37,41,43,47,53,59,61,67,71,73):
        if (m*35*216)%p==0:continue
        masks.intersection_update(local(m,r,p,None))
    assert masks
    return sorted(masks)
if __name__=='__main__':
    rows=list(map(json.loads,(ROOT/'all-local-selmer2.jsonl').read_text().splitlines()))
    verified=[]
    for r in rows:
        final,extra=check(r)
        verified.append(dict(a=r['a'],b=r['b'],small_prime_survivors=r['remaining'],
                             ramified_tests=extra,with_ramified_places=final))
    assert len(verified)==20 and all(not r['with_ramified_places'] for r in verified)
    result=dict(verified=verified,positive_control=control())
    (ROOT/'selmer-audit.json').write_text(json.dumps(result,indent=2)+'\n')
    print([r for r in verified if r['with_ramified_places']], 'control',result['positive_control'])
