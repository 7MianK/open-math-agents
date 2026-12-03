"""Reconstruct the exact four positive input coordinates and all denominators."""
from fractions import Fraction
from math import prod
from pathlib import Path
import json
from sympy import integer_nthroot
from squarepencil import calc,pol
from gaussian_obstruction import elementary,reps
here=Path(__file__).resolve().parent
assert pol.degree()==36
for u,v,fac,r,K in json.loads((here/'gaussian.json').read_text()):
    m=u*u+2*v*v;h=Fraction(u*u,m);w=3-h
    a=3*w*w+1-h**6-6*h**3*w;f=a+12*h**3*w
    c=h*(3*w*w-1+h**6-6*w);b=c+12*h*w
    assert prod(p**e for p,e in fac)==r and K==calc(u,v) and K%r==0
    scale,ok=integer_nthroot(K//r,6);assert ok
    a,b,c,f=[s*Fraction(m**7,u*v*int(scale)) for s in (a,b,c,f)]
    assert 0<min(a,b,c) and max(a,b,c)<f and len({a,b,c,f})==4
    assert a**3+b**3==f**3+c**3 and f**6-a**6-b**6-c**6==r
    assert r%72==2
    print(f'{u},{v}: positive rational A,B,C,F reconstructed; cube identity and normalized sixth-power gap exact')
fac=[(2,1),(5,1),(73,1)]
assert {(a,b) for a,b in reps(fac) if not elementary(a,b,fac)}=={(-1,27),(27,-1)}
print('Control 730=1^6+3^6 retains both expected conjugate/unit allocations.')
