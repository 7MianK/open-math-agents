"""Recover the actual global labels of four known rational pairs."""
from math import isqrt,prod
from sympy import factorint, integer_nthroot
from descent import allocations, multiply, power, screen
from split import tryrow
from joint import test,ereps,emul,epow

def strip(n):
    return [(int(p),int(e%6)) for p,e in factorint(n).items() if e%6]

def label(target,fac,eisenstein,condition):
    reps=ereps(fac) if eisenstein else allocations(fac)
    mult,powring=(emul,epow) if eisenstein else (multiply,power)
    units=[(1,0)] if eisenstein else [(1,0),(-1,0),(0,1),(0,-1)]
    a,b=target
    norm=a*a+b*b-(a*b if eisenstein else 0)
    n0=prod(p**e for p,e in fac)
    h,exact=integer_nthroot(norm//n0,6);assert exact and h**6*n0==norm
    bound=2*isqrt(h)+2
    roots=[powring((x,y),6) for x in range(-bound,bound+1) for y in range(-bound,bound+1) if x*x+y*y-(x*y if eisenstein else 0)==h]
    for rep in reps:
        if any(mult(mult(unit,rep),v)==target for unit in units for v in roots):
            assert condition(*rep) is None
            return rep
    raise AssertionError(target)
for u,v,w in [(1,2,1),(3,5,1),(44,117,5),(356,2049,1)]:
    n=(u**6+v**6)//w**6
    assert n*w**6==u**6+v**6
    L=u*u+v*v;D=u**4-u*u*v*v+v**4
    f,g=strip(L),strip(D);A=prod(p**e for p,e in f);B=prod(p**e for p,e in g)
    fs=strip(n)
    assert A*B==prod(p**e for p,e in fs)
    assert tryrow(A,B,fs,A*B==2) is None
    k=label((u**3,v**3),fs,False,lambda a,b:screen(a,b,fs))
    j=label((u,v),f,False,lambda a,b:test((a,b),B,True))
    e=label((u*u,v*v),g,True,lambda a,b:test((a,b),A,False))
    print(u,v,w,n,k,(A,B),j,e)
