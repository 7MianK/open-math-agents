#!/usr/bin/env python3
"""Transform actual curve points back into the sextic equation and check their reductions."""
from math import gcd,prod
from fractions import Fraction as F
from sympy import primerange,integer_nthroot
from pathlib import Path
import json,re
from pari_ranks import N,rows
from isogeny import certificate
ROOT=Path(__file__).resolve().parent
def points():
    jobs={c:(a,b,h) for c,a,b,h in rows()}
    sets={d:set() for d in jobs}
    for f in ROOT.glob('pari*.jsonl'):
        for row in map(json.loads,f.read_text().splitlines()):
            if len(row['output'])==2:
                s=row['output'][1].split(', [',1)[1]
                for u,v in re.findall(r'\[(-?[0-9/]+), (-?[0-9/]+)\]',s):
                    sets[row['c']].add((F(u),F(v)))
    for f in ROOT.glob('cover-*.txt'):
        for line in f.read_text().splitlines():
            if not line.startswith('H '): continue
            d,A,B,C,u,v,w=map(int,line.split()[1:])
            assert A*B*C==d and A*u**3+B*v**3==C*w**3
            U=F(-4*A*B*u*v,w*w);V=F(4*A*B*(A*u**3-B*v**3),w**3)
            assert V*V==U**3+16*d*d
            X=(U**3+64*d*d)/U**2
            Y=V*(U**3-128*d*d)/U**3
            sets[d].add((X,Y))
    return [(d,*jobs[d],P) for d in sets for P in sorted(sets[d])]

def add(P,Q,p):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u:
        if (y+v)%p==0:return None
        m=3*x*x*pow(2*y,-1,p)%p
    else:m=(y-v)*pow(x-u,-1,p)%p
    xx=(m*m-u-x)%p
    return xx,(m*(x-xx)-y)%p
def mult(n,P,p):
    Q=None
    while n:
        if n&1:Q=add(Q,P,p)
        P=add(P,P,p);n//=2
    return Q
def red(x,p):
    return x.numerator*pow(x.denominator,-1,p)%p
def lift(N,d,a,b,h,P):
    X,Y=P
    assert Y*Y==X**3-432*d*d
    x=F(h,b)*(36*d+Y)/(6*X)
    y=F(h,b)*(36*d-Y)/(6*X)
    assert x**3+y**3==F(a,b)
    r=F(N,1)/(1+x**6+y**6)
    root,ok=integer_nthroot(r.numerator,6)
    den,dok=integer_nthroot(r.denominator,6)
    sixth=str(F(int(root),int(den))) if ok and dok else None
    return dict(P=list(map(str,P)),x=str(x),y=str(y),sixth=sixth)
def sieve(N,d,a,b,h,P,B):
    from sympy.ntheory import factorint
    need=set(map(int,factorint(B)));saturation={}
    surviving=set(range(B));used=[]
    for p in primerange(5,2500):
        p=int(p)
        if 6*d*N*a*b*h%p==0:continue
        curve=[]
        square={}
        for y in range(p):square.setdefault(y*y%p,[]).append(y)
        base=-432*d*d%p
        for x in range(p):
            curve.extend((x,y) for y in square.get((x**3+base)%p,()))
        order=len(curve)+1
        R=tuple(red(c,p) for c in P) if all(c.denominator%p for c in P) else None
        for ell in sorted(need):
            if order%ell==0 and R is not None and not any(mult(ell,Q,p)==R for Q in curve):
                need.remove(ell);saturation[ell]=p
        if B%order==0 and surviving:
            Q=None; seq=[]; power={pow(z,6,p) for z in range(p)}
            while not seq or Q is not None:
                if Q is None:
                    # At infinity numerators tend to a nonzero opposite pair; use projective closure.
                    val=2*pow(N,-1,p)%p
                else:
                    X,Y=Q
                    A=h*(36*d+Y); C=h*(36*d-Y); D=6*b*X
                    # X=0, Y²=-432d²; both numerators cannot be zero at a good prime.
                    val=(pow(A,6,p)+pow(C,6,p)+pow(D,6,p))*pow(N,-1,p)%p
                seq.append(val in power);Q=add(Q,R,p)
            prev=len(surviving)
            surviving={n for n in surviving if seq[n%len(seq)]}
            if len(surviving)!=prev:used.append([p,order,len(seq),len(surviving)])
        if not need and not surviving:break
    return dict(B=B,unsaturated=sorted(need),saturation=saturation,primes=used,
                remaining=len(surviving),sample=sorted(surviving)[:16])
if __name__=='__main__':
    out=[]
    for d,a,b,h,P in points():
        l=lift(N,d,a,b,h,P)
        cert=sieve(N,d,a,b,h,P,5040)
        out.append(dict(d=d,a=a,b=b,lift=l,cyclic_sieve=cert))
        print(d,l['sixth'],cert['remaining'],cert['unsaturated'],flush=True)
    planted=lift(6**6+3**6+2**6,35,35,216,36,(F(84),F(-252)))
    assert planted['sixth']=='6'
    positive=[certificate((d,1,1,1))['rank_upper'] for d in (7,19,35,91,1729)]
    (ROOT/'point-lifts.json').write_text(json.dumps(dict(rows=out,planted=planted,
                       positive_rank_upper_checks=positive),indent=2)+'\n')
