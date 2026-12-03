"""Check the cyclic-isogeny inverse and the additional flex elliptic maps."""
from sympy import symbols,expand,factor,diff,discriminant,resultant,Poly
from itertools import product
from fractions import Fraction
u,v,t=symbols('u v t')
P=2*u**3+30*u**2*v+30*u*v**2+3*v**3
H=2*(40*u**2+47*u*v+35*v**2)
G=-706*u**3-990*u**2*v+690*u*v**2+559*v**3
assert expand(G**2-H**3+3391*P**2)==0
D=t**2+3391
expr=expand(70**3*(G+t*P)-(559+3*t)*((47+t)*u+70*v)**3)
assert Poly(expr,t).rem(Poly(D,t)).is_zero
g=P.subs(v,1)
a=discriminant(g,u)
assert a==366228
assert expand(diff(G.subs(v,1),u)*g-G.subs(v,1)*diff(g,u)+12*(40*u*u+47*u+35)**2)==0
print('cubic discriminant, degree-three Mordell constant, monotonicity squared quadratic',a,-3391,[40,47,35])

for A,B,C,D in [(2,30,30,3),(3,30,30,2)]:
    F=A*t**3+B*t**2+C*t+D
    d0=B+3*A*u
    m=C-3*A*u*u
    quartic=factor(discriminant(F-A*(t-u)**3,t))
    q=Poly(quartic,u).primitive()[1]
    if q.LC()<0:q=-q
    remainder=Poly(expand(4*d0*(F-A*(t-u)**3)-(2*d0*t+m)**2),u).rem(q)
    assert remainder.is_zero and q.is_irreducible
    h=3*m+4*u*d0
    slope_poly=Poly(resultant(q.as_expr(),2*d0*v-h,u),v).primitive()[1]
    assert slope_poly.degree()==4 and slope_poly.is_irreducible
    print('quartic and primitive polynomial of differential coefficient:',q.as_expr(),slope_poly.as_expr())

# Planted examples for an arbitrary cubic f=A*t^3+B*t^2+C*t+D
# use K=Q[u]/(q) with exact rational algebra.
from sympy import QQ
for A,B,C,D,ds,zs,ws in [(2,30,30,3,73,117,5),(3,30,30,2,117,73,5)]:
    F=A*t**3+B*t*t+C*t+D
    t0=QQ(ds**2,zs**2);w0=QQ(ws,zs)
    q=Poly(discriminant(F-A*(t-u)**3,t),u,domain=QQ).monic()
    red=lambda p:Poly(p,u,domain=QQ).rem(q).as_expr()
    c=B+3*A*u; c_inv=Poly(c,u,domain=QQ).invert(q).as_expr()
    b=red((C-3*A*u*u)*c_inv/2)
    n=int(F.subs(t,t0)/w0**6)
    X=red(-A*c*(t0-u)/w0**2);Y=red(A*c**2*(t0+b)/w0**3)
    # For A=3 the rational Mordell constant is scaled generally as X=-A c B1.
    # The resulting model has X^3 + A^2*c^3*N = Y^2.
    assert red(Y**2-X**3-A*A*c**3*n)==0
    r=red(-X*c_inv/A)
    assert r==red((ds*ds-u*zs*zs)/ws**2)
    s=Poly(r,u,domain=QQ)
    print('field control',A,'N',n,'recovered (d/w)^2 and (z/w)^2',s.nth(0),-s.nth(1))
