"""Exact projective chord maps over Q[s] with finite-field branch certificates."""
from flint import fmpq, fmpq_poly as P, fmpz_mod_poly_ctx
from fractions import Fraction as Q
from functools import reduce
from math import gcd
import os,sys
s=P([0,1]);one=P([1]);n=1-65*s**6

def chord(n,p,q):
    a=sum(p[i]*q[i]**2 for i in range(3))-n*p[3]*q[3]**2
    b=sum(p[i]**2*q[i] for i in range(3))-n*p[3]**2*q[3]
    v=[a*x-b*y for x,y in zip(p,q)]
    g=reduce(lambda x,y:x.gcd(y),v)
    v=[i//g for i in v]
    scale=v[3].leading_coefficient()
    v=[i/scale for i in v]
    print('chord degrees', [z.degree() for z in v],flush=True)
    return v
def curve(n,h):
    q=(3*n*h**3-1)/2
    return [q**3-3*q*q+1,-q**3+3*q*q+6*q+2,3*q*(1+2*q),3*h*(q+1)**2]
def source(n,h,k):
    q=curve(n,k)
    return chord(n,curve(n,h),[q[2],q[1],q[0],q[3]])
def arc():
    H=one;K=one/3
    fixed=source(n,H,K)
    R=chord(n,[one,-s**2,-4*s**2,one],fixed)
    move=source(n,H+fmpq(310988,366795)*s,K-fmpq(252343016,313609725)*s)
    return chord(n,R,move)
def main():
    v=arc()
    assert [i.degree() for i in v]==[510,512,512,510]
    assert v[1](0)==v[2](0)==0 and v[3](0)!=0 and v[0](0)==v[3](0)
    assert v[1].derivative()(0)==v[3](0) and v[2].derivative()(0)==4*v[3](0)
    assert sum(z**3 for z in v[:3]) == n*v[3]**3
    print("Exact cubic identity checked over Q[s].")
    p=1009
    C=fmpz_mod_poly_ctx(p)
    def modulo(z):return C([int(e)%p for e in z.numer().coeffs()])*pow(int(z.denom()),-1,p)
    h=list(map(modulo,v));red=[h[0],h[1]//C([0,1]),h[2]//C([0,1]),h[3]]
    assert [f.degree() for f in red]==[510,511,511,510]
    for i,f in enumerate(red):
        assert f[0]!=0 and f.gcd(f.derivative()).degree()==0
        assert all(f.gcd(g).degree()==0 for g in red[:i])
    print('four primitive distinct squarefree branch blocks over Q via p=1009', [f.degree() for f in red])
    for t in [fmpq(1,11),fmpq(1,13)]:
        point=[z(t*t) for z in v]
        assert sum(z**3 for z in point[:3])==(1-65*t**12)*point[3]**3
    print('Boundary jets, positive-parameter test points, and complete degrees checked.')
if __name__=='__main__':main()
