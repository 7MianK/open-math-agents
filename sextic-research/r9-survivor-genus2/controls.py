"""Independently identify the exact occurring cube coset for integral and rational controls."""
from fractions import Fraction as Q
from math import gcd,isqrt
from elements import generators,gp
from sieve import sieve
from sympy import factorint
import json

def run(x,y,z,w):
    n1=(x**6+y**6+z**6)
    assert n1%w**6==0
    n=n1//w**6
    s=Q(x**3+y**3,z**3);a,b=s.numerator,s.denominator
    d,reps=generators(a,b,n,tuple(map(int,factorint(n))))
    v=b*Q(x**3-y**3,z**3);c=a*a+2*b*b
    assert v*v+c==2*n*b*b*Q(w,z)**6 and d>3
    h=isqrt(c//d)
    # Verify exactly which classes beta have (v + h*sqrt(-d))/beta a cube in K.
    setup=f'K=nfinit(y^2+{d});z=Mod({v}+{h}*y,K.pol);'
    source=[setup]
    for g,j,t in reps:
        source.append(f'u=Mod(({g}+{j}*y)/{t},K.pol);print(#nfroots(K,x^3-z/u));')
    exact=[i for i,k in enumerate(gp('\n'.join(source))) if k]
    assert exact
    r=sieve(a,b,d,reps,n=n)
    assert set(exact) <= set(r['survivors']), (s,exact,r)
    return dict(x=x,y=y,z=z,w=w,n=n,slope=[a,b],alpha_classes=len(reps),matched=exact,after_sieve=r['survivors'])

if __name__=='__main__':
    for row in [(1,2,3,1),(5,9,1,1),(9,21,5,1),(5,44,117,5),(1,7,4,1)]:
        print(json.dumps(run(*row)),flush=True)
