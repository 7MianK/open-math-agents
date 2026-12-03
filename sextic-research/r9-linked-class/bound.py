"""Rational upper bound for the real quadratic L-value."""
from fractions import Fraction as F
from math import prod, factorial, isqrt
from pathlib import Path

HERE=Path(__file__).resolve().parent
delta=9807640628044086463831784
bound,plus,minus,head,unit=map(int,(HERE/'head.txt').read_text().split())
assert (bound,unit)==(200_000_000,2**60)
x=10**14
removed=(3,11,23,41)
for p in removed:assert pow(delta,(p-1)//2,p)==p-1
assert delta%2==delta%37==0
P=prod(F(p+1,p) for p in removed)
rho=prod(F(p-1,p) for p in (*removed,2,37))
t=F(105,8)
assert sum(t**j/factorial(j) for j in range(70))>F(x,bound)
assert sum(F(1,factorial(j)) for j in range(5))>F(8,3)
integral=t-F(3,8)+F(bound,x)
fourier=F(8*(isqrt(delta)+1),x)
upper=(F(head+plus,unit)+F(bound,x)+rho*integral+F(128,bound)+fourier)/P
assert upper<F(37,10)
rmin=(isqrt(delta)+1)*upper/96
print('L(1,chi) <',upper,'<',float(upper))
print('A fundamental regulator above',-(-rmin.numerator//rmin.denominator),'will imply h<48.')
