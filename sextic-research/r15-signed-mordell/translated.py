"""Verify the square classes of -x(nP+T)/q symbolically by rational group addition."""
from sympy import cancel, factor, factor_list, ground_roots, Rational
from maps import t,q,P,S,add
from fractions import Fraction
from math import isqrt
H=27*t**4-18*t**2-1
J=H+24*t
targets=[2*t*(t+1),t*(t-1)*(3*t-1),6*t*(3*t*t+1)*(9*t**3-9*t*t-9*t+1),8*t*(t+1)*(3*t+1)*H*J]
point=None
for n,target in enumerate(targets,1):
    point=add(point,P)
    x,y=add(point,S)
    a,b=cancel(-x/(q*target)).as_numer_denom()
    l,num=factor_list(a);h,den=factor_list(b)
    c=Fraction(int(l),int(h))
    assert c>0 and isqrt(c.numerator)**2==c.numerator and isqrt(c.denominator)**2==c.denominator
    assert all(e%2==0 for poly,e in num+den)
    roots=set().union(*(ground_roots(pol,t) for pol in [a,b,target,*cancel(y/q).as_numer_denom()]))
    assert roots<={0,1,-1,Rational(1,3),Rational(-1,3)}
    print(n,'square-class identity verified; exceptional roots',sorted(map(str,roots)))
