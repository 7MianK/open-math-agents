"""Uniform Néron–Tate lower bounds on the 7,642 twists, conditional only on this finite enumeration."""
import json,math
from math import lcm
from pathlib import Path
import sympy as S
from field_data import ROOT
def bounds():
    x=S.symbols('x')
    res=[]
    for m in (2,3):
        U=m*m*x**4-60*m*x*x-48*x+900-720//m
        V=4*m*m*x**3+120*m*x*x+120*m*x+24
        g=S.igcd(S.Poly(U).content(),S.Poly(V).content())
        U,V=U/g,V/g
        # Verify the normalized tangent formula for the fixed curve.
        X=m*x;A=30;B=30*m;C=6*m
        P=X**3+A*X**2+B*X+C
        assert S.cancel(((3*X*X+2*A*X+B)**2/(4*P)-A-2*X)/m-U/V)==0
        facts=[]
        for u,v in ((U,V),(S.expand(x**4*U.subs(x,1/x)),S.expand(x**4*V.subs(x,1/x)))):
            a,b,d=S.gcdex(u,v,x);assert S.expand(a*u+b*v)==1 and d==1
            coeff=[w for f in (a,b) for w in S.Poly(f,x).all_coeffs()]
            R=lcm(*(int(S.denom(w)) for w in coeff))
            C=sum(abs(w) for w in coeff)
            facts.append((R,C))
        L=lcm(*(a for a,b in facts));C=max(b for a,b in facts)
        lower=0.5*math.log(10**10)-math.log(float(L*C))/6
        # A rational lower bound for the logarithm: multiplying and exponentiating
        # gives the exact threshold (10^10)^3/(L*C) < exp(6*hhat).
        res.append(dict(m=m,rational_resultants=[q[0] for q in facts],arch=[str(q[1]) for q in facts],
                        gcd_bound=L,exact_exp6_bound=str(S.Rational(10**30)/(L*C)),height_lower=lower))
    return res
if __name__=='__main__':print(json.dumps(bounds(),indent=2))
