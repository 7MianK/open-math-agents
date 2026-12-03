"""Check the substitutions, two published positive identities, and a real interval certificate."""
from fractions import Fraction as Q
from pathlib import Path
from math import isqrt
from sympy import symbols,factor,expand,simplify
from mpmath import iv
d,e,k,ta,tb=symbols('d e k a b')
x=-4*ta*tb;y=4*ta*tb*(ta-tb);kk=ta*tb*(ta+tb+2)
assert expand(y*y-x**3-(2*x+4*kk)**2)==0
assert simplify(-(4*kk+y)/(2*x)-(1+ta))==0 and simplify(-(4*kk-y)/(2*x)-(1+tb))==0
assert simplify(-(4*kk+x)/x-(1+ta+tb))==0
q=symbols('z');assert expand((1-q)**6+2*q**6+2*q**3-1-3*q*(q*q-q+1)*(q**3-q*q+3*q-2))==0
assert sum(a**6 for a in (74,234,402,474,702,894,1077))==1141**6
assert sum(a**6 for a in (51744,48342,44310,42966,9402,8715,7574))==59819**6
left=(3,19,22);right=(-23,10,-15);assert all(sum(x**i for x in left)==sum(x**i for x in right) for i in (2,6))
D=[a*a-b*b for a,b in zip(left,right)];P=[a*b for a,b in zip(left,right)]
assert all(D[j]+D[(j+1)%3]+P[(j+1)%3]-P[j]==0 for j in range(3))
print('Two cited seventh-summand identities, the published K3 control, and reconstruction identities passed.')
iv.dps=1300
I=iv.mpf
def fi(a,b=1):return I(a)/I(b)
K=fi(481,625);PE=(fi(-416,625),fi(25948,15625));T=(fi(0),4*K)
def add(U,V,twice=False):
    if U is None:return V
    if V is None:return U
    x,y=U;s,t=V
    lam=(3*x*x+8*x+16*K)/(2*y) if twice else (t-y)/(s-x)
    z=lam*lam-4-x-s
    return z,lam*(x-z)-y
def mul(n,U):
    R=None
    while n:
        if n%2:R=add(R,U)
        n//=2
        if n:U=add(U,U,True)
    return R
x,y=add(T,mul(2982,PE))
a=-(4*K+y)/(2*x);b=-(4*K-y)/(2*x);f=a+b-1
for v,lo,hi in [(a,1038,1039),(b,4563,4564),(f,4601,4602)]:assert 1000*v>lo and 1000*v<hi
print('Outward-rounded interval proof: (alpha,beta,gamma) in (1.038,1.039) x (4.563,4.564) x (4.601,4.602).')
