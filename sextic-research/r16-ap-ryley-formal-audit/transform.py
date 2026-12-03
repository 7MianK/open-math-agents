"""Check the exact rational substitutions for the Ryley consequence."""
import sympy as S
q,h,x=S.symbols('q h x', nonzero=True)
U=q**3-3*q**2+1
V=-q**3+3*q**2+6*q+2
W=3*q*(1+2*q)
N=(1+2*q)/(3*h**3)
Z=3*h*(q+1)**2
assert S.cancel((U**3+V**3+W**3)/Z**3-N)==0
assert S.cancel((U+V)/Z - 3*N*h**2/(q+1)**2)==0
f=(x**2+18*x+27)*(x**3+27*x**2+162*x+243)
assert S.cancel(f.subs(x,-9/(q+1)) - 81**2*(-U*V)/(q+1)**6)==0
assert S.cancel((-U/V).subs(q,S.Rational(-1,2)))==1
assert V.subs(q,-1)==0 and U.subs(q,-1)!=0
print("All exact identities and exceptional ratio verified.")
