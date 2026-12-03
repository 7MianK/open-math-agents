"""Exact rational A=a/b search on the b=2t,w=3t,v=3t^3 tangent subfamily."""
from fractions import Fraction as Q
from math import gcd, isqrt
from sympy import integer_nthroot, primerange
from flint import fmpq, fmpq_poly
import numpy as np

def get_slopes(p):
    sq={a*a%p for a in range(p)}
    sixth={pow(a,6,p) for a in range(p)}
    out=set()
    for a in range(p):
        x=a*a%p
        h=(1-pow(x,3,p))%p
        # Nonintegral U gives a root above y=infinity in the projective cubic.
        if (1-h*h)%p==0:
            out.add(a)
            continue
        for y in sq:
            d=(y+9*x*x+208)%p
            if ((d-793)*d*d-(y**3+729)*h*h)%p:continue
            # If d=0, always retain this possible pole for t.
            if d==0 or (h*pow(d,-1,p))%p in sixth:
                out.add(a)
                break
    assert 1 in out
    return out

def exact(a,b):
    A=Q(a,b);x=fmpq(a*a,b*b)
    Y=fmpq_poly([0,1])
    g=(Y+9*x**2+208)
    F=(g-793)*g**2-(Y**3+729)*(1-x**3)**2
    out=[]
    for lin,_ in F.factor()[1]:
        if lin.degree()!=1:continue
        y=Q(str(-lin[0]/lin[1]))
        if y<=0:continue
        u,v=isqrt(y.numerator),isqrt(y.denominator)
        if u*u!=y.numerator or v*v!=y.denominator:continue
        U=Q(u,v)
        t6=(1-A**6)/(y+9*A**4+208)
        if t6<=0:continue
        n,ok_n=integer_nthroot(t6.numerator,6)
        q,ok_q=integer_nthroot(t6.denominator,6)
        if not (ok_n and ok_q):continue
        t=Q(n,q)
        sol=(A,2*t,t**3*U,3*t**3,3*t)
        assert sum(i**6 for i in sol)==1
        out.append(sol)
    return out

def main(bound):
    tests=[]
    for p in primerange(5,240):
        allowed=get_slopes(p)
        if len(allowed)==p:continue
        mask=np.zeros(p,dtype=bool)
        mask[list(allowed)]=1
        tests.append((len(allowed)/p,p,mask,[0]+[pow(i,-1,p) for i in range(1,p)]))
    tests.sort(key=lambda row:row[0])
    print("restrictive primes",len(tests),"initial",[(p,int(mask.sum())) for _,p,mask,_ in tests[:6]])
    survivors=[]
    for b in range(2,bound+1):
        aa=np.arange(1,b,dtype=np.int64)
        for _,p,mask,inv in tests:
            if not aa.size:break
            if b%p:
                aa=aa[mask[((aa%p)*inv[b%p])%p]]
        for a in aa:
            if gcd(a,b)==1:survivors.append((int(a),b))
    print("0<A<1 and A denominator at most",bound,"coprime modular survivors",survivors)
    print("actual positive lifts",[P for a,b in survivors for P in exact(a,b)])
if __name__=="__main__":
    import sys
    main(int(sys.argv[1]) if len(sys.argv)>1 else 5000)
