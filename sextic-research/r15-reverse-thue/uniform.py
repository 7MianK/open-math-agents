"""Exact simultaneous bound and common-CF certificate; integers throughout."""
from math import isqrt
from fractions import Fraction as Rat
from pathlib import Path
import argparse,json,sys
ROOT=Path(__file__).resolve().parent
def root(n,k):
    if n<2:return n
    x=1<<((n.bit_length()+k-1)//k)
    while True:
        y=((k-1)*x+n//x**(k-1))//k
        if y>=x:return x
        x=y

def cfg(q):
    # xi=b/c*cuberoot(q), xi^3=1+delta/M; K bounds coefficient denominators.
    M,delta,b,c,K={2:(125,3,4,5,Rat(7,4)),65:(64,1,1,4,Rat(21,4)),4097:(4096,1,1,16,Rat(21,4))}[q]
    assert Rat(b**3*q,c**3)==Rat(M+delta,M)
    assert K*K>=(3 if delta==3 else 27)
    coef=4*K*(M+delta)
    Q=-(-coef.numerator//coef.denominator)
    E=int(Rat(4*M,delta**2)/K)
    assert Q**100<=E**199
    return M,delta,b,c,K,Q,E

def convergents(q,H,threshold=1250000):
    M,d,b,c,K,Q,E=cfg(q)
    L=3*H**6
    B=(8*b*c*c*L*Q*Q)**50 # bounds unreduced A, hence also reduced denominators
    nbits=2*B.bit_length()+128
    scale=1<<nbits
    s=root(q*scale**6,6)
    assert s**6<q*scale**6<(s+1)**6
    x,y=s,scale;X,Y=s+1,scale
    p0,p1=0,1;a0,a1=1,0
    terms=0; rows=[]
    while True:
        c0,t=divmod(x,y);c1,T=divmod(X,Y)
        assert c0==c1,'increase interval precision'
        p0,p1=p1,p0+c0*p1;a0,a1=a1,a0+c0*a1
        terms+=1
        if a1>B:break
        if terms%2==0: # positive residual for upper convergents (starting floor at index zero)
            n=p1**6-q*a1**6
            assert n>0
            if n<=L:
                g=root(L//n,6)
                rows.append([p1,a1,n,g,p1*g])
        x,y=y,t;X,Y=Y,T
    # For nonconvergents of beta, A^4 <= H^6 / beta^5 and F^6 <= q A^6 + L.
    # Raise A^4 <= H^6/q^(5/6) to the sixth power.
    A0=root(H**36//q**5,24)
    F0=root(q*A0**6+L,6)
    return dict(q=q,H=H,L=L,Q=Q,E=E,Pade_A_bound_bits=B.bit_length(),
                interval_bits=nbits,common_CF_terms=terms,nonconvergent_A_bound=A0,
                nonconvergent_F_bound=F0,upper_convergents=rows,
                above_threshold=[r for r in rows if r[-1]>threshold],
                maximum_F=max([F0]+[r[-1] for r in rows]))
if __name__=='__main__':
    H=int(sys.argv[1])
    result=[convergents(q,H) for q in (2,65,4097)]
    (ROOT/f'uniform-{H}.json').write_text(json.dumps(result,indent=1)+'\n')
    for r in result:print(r['q'],r['nonconvergent_F_bound'],r['upper_convergents'],r['maximum_F'])
