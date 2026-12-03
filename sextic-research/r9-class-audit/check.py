"""Recompute a rational enclosure, using a direct Jacobi numerator sum and a slightly tighter head error."""
from fractions import Fraction as F
from math import isqrt,prod,factorial
from pathlib import Path
r=Path(__file__).resolve().parent
B,pos,neg,H,Q=map(int,(r/'direct-head.txt').read_text().split());X=10**14
q=8*37*1409*1663681*14134868843801;I=(3,11,23,41);E=prod(1+F(1,p) for p in I);rho=prod(1-F(1,p) for p in (2,37,*I))
assert all(pow(q,(p-1)//2,p)==p-1 for p in I) and q%74==0
sqrt=isqrt(q)+1
assert F(X,B)<sum(F(105,8)**j/factorial(j) for j in range(70)) and F(8,3)<sum(F(1,factorial(j)) for j in range(5))
head=F(H+pos,Q)+F(neg,X)
tail=rho*(F(105,8)-F(3,8)+F(B,X))+F(2*2**6,B)
err=F(2**len(I)*sqrt,2*X)
L=(head+tail+err)/E
assert L<F(3694965827,10**9)
bound=L*sqrt/96
print('Using the exact number of negative terms to control the smoothed head gives')
print('L <',L, 'or', float(L))
print('Sufficient lower bound on the fundamental regulator:', -(-bound.numerator//bound.denominator))
