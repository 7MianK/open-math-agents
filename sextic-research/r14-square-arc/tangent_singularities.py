"""Rational singularity constraints and the small Mordell curves in the genus proof."""
from sympy import factor, resultant, simplify, symbols
x,z,k,m,r,d,p=symbols("x z k m r d p")
h=1-x**3
b=z**3+1
v=z+x**2+k
f=(v-m*k)*v**2-b*h**2
critical=z*z*h+x*b
assert simplify(f.diff(x)-2*x*f.diff(z)-6*x*h*critical)==0
assert simplify(critical-(x*z+1)*(-x**2*z+x+z**2))==0
assert simplify(3*f-v*f.diff(z)+h**2*(3*b-3*v*z*z)+m*k*v*v)==0
assert factor((p**3-3*p*z*z+2*b/h).subs(z,-1/x)*x**3)==(p*x-2)*(p*x+1)**2
L=(4*m-3)*k**3-4*m+12
M=1-r**-2+r**-4;K=r**4*(1+r*r)/d**2
expect=r**12*(1+r*r)**2*(2-r*r)**2-4*d**6*(1-2*r*r)
assert simplify(L.subs({m:M,k:K})*d**6*r**4/(1+r**2)-expect)==0
E1=[(X,Y) for X in range(5) for Y in range(5) if (Y**2-X**3-1)%5==0]
assert len(E1)+1==6
assert all((-a**4+6*a*a*b*b+3*b**4)%9 not in {0,1,4,7}
           for a in range(9) for b in range(9) if a%3 or b%3)
u=symbols('u')
Y=4*(2/u-1);X=-4/x
assert simplify(Y**2-X**3-16-64*(u**2-u*x**3+x**3)/(u**2*x**3))==0
X1=(x**3+64)/x**2
assert simplify((x**3+16)*(x**3-128)**2/x**6-X1**3+432)==0
assert all(i**3-12*i*i+64!=0 for a in (1,2,4,8,16,32,64) for i in [a,-a])
print("Critical-factor identity, x=0 Mordell substitution, and xz=-1 factor checked.")
print("E1(F5) order",len(E1)+1,"and 2-isogeny descent modulo 9 checked.")
print("Second critical locus maps to E16; isogeny to E(-432) checked; inverse cubics have no roots.")
