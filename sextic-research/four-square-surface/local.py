"""Simultaneous local affine and pole-chart test for a four-square seed."""
from functools import cache
from itertools import combinations_with_replacement
from math import gcd,isqrt
from sympy import primerange

def vp(n,p):
    if n==0:raise ValueError('positive integer required')
    v=0
    while n%p==0:v+=1;n//=p
    return v
@cache
def unit_six(m,p):return {pow(w,6,m) for w in range(1,m) if w%p}
@cache
def unit_sq(m,p):return {w*w%m for w in range(1,m) if w%p}

def possible(res,extra,p,k,degree):
    # res known mod p^k; extra is a known power of p removed beforehand.
    mod=p**k
    res%=mod
    if not res:return True
    j=vp(res,p)
    return (j+extra)%degree==0 and (res//p**j in (unit_six if degree==6 else unit_sq)(mod//p**j,p))
def squares_in_Qp(n,p):
    v=vp(n,p);a=n//p**v
    return v%2==0 and (a%8==1 if p==2 else pow(a,(p-1)//2,p)==1)
def obstruction(T,S,p,k):
    # If 3T is already a square, no exclusion is needed at this prime.
    if squares_in_Qp(3*T,p):return False
    q=p**k;P=T**3-S
    for x in range(q):
        if possible(x*x+T,0,p,k,2) and possible(3*T*x**4+3*T*T*x*x+P,0,p,k,6):return False
    # Nonunit denominator z normalizes to x=1. With z=p^v*u (u a unit),
    # coefficients of R/z² = A+B*u²+C*u⁴. Above a finite valuation, R/z²
    # shares the Qp squareclass of A=3T. Such v can never work.
    A=3*T;vA=vp(A,p);delta=3 if p==2 else 1
    for v in range(1,vA+delta+2):
        B=3*T*T*p**(2*v);C=P*p**(4*v)
        if min(vp(B,p),vp(C,p))>=vA+delta:return True
        g=min(vA,vp(B,p),vp(C,p));a,b,c=A//p**g,B//p**g,C//p**g
        for u in range(q):
            if u%p and possible(1+T*p**(2*v)*u*u,0,p,k,2) and possible(u*u*(a+b*u*u+c*u**4),2*v+g,p,k,6):return False
    raise RuntimeError('missing tail')
PTESTS=[(2,7),(3,5),(7,3),(13,2),(19,2),(5,3),(11,2),(17,2),(23,2)]+[(p,1) for p in primerange(29,101)]
def cert(s):
    T=sum(x*x for x in s);S=sum(x**6 for x in s)
    return next(((p,k) for p,k in PTESTS if obstruction(T,S,p,k)),None)
if __name__=='__main__':
    import sys,json,collections
    B=int(sys.argv[1]);out=[]
    for s in combinations_with_replacement(range(1,B+1),3):
        if gcd(*s)==1:
            pk=cert(s)
            out.append([s,pk])
    with open(f'local{B}.json','w')as f:json.dump(out,f)
    print(collections.Counter(str(o[1]) for o in out))
