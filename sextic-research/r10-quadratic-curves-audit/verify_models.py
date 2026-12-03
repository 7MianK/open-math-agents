"""Verify real polynomial identities and all four nonconstant dyadic-independent 7-adic shapes."""
from sympy import expand, sqrt, symbols
from fractions import Fraction
from itertools import product

t,u=symbols('t u')
F=t*t+u*u
X=t*t-u*u
Y=2*t*u
assert expand(X*X+Y*Y-F*F)==0
c=sqrt(-10)/10
def centered(x,y):
    return [x,y,(x+y)/sqrt(2),(x-y)/sqrt(2)]
def mixed(x,y):
    return [c*F+x,c*F-x,c*F+y,c*F-y]
for forms,lam in [(centered(X,Y),Fraction(5,4)),
                  (centered(X+2*Y,Y-2*X),Fraction(625,4)),
                  (mixed(X,Y),Fraction(-88,125)),
                  (mixed((X+Y)/sqrt(2),(X-Y)/sqrt(2)),Fraction(-88,125))]:
    assert expand(sum(q**6 for q in forms)-lam*F**6)==0
print('identities verified for four exact local shapes')

# coefficients of F,X,Y in (t^2,tu,u^2), arithmetic entirely over F7
f,x,y=(1,0,1),(1,0,-1),(0,2,0)
def add(a,b):return tuple((i+j)%7 for i,j in zip(a,b))
def scale(k,x):return tuple(k*v%7 for v in x)
def sub(a,b):return add(a,scale(-1,b))
def norm(x):return scale(pow(next(v for v in x if v%7),-1,7),x)
# choose sqrt(2)=3, c=3, both lift by Hensel
assert 3**2%7==2 and (10*3**2+1)%7==0
h=pow(3,-1,7)
for kind,a,b in [('center',x,y),('center',add(x,scale(2,y)),sub(y,scale(2,x))),
                 ('mixed',x,y),('mixed',scale(h,add(x,y)),scale(h,sub(x,y)))]:
    forms=([a,b,scale(h,add(a,b)),scale(h,sub(a,b))] if kind=='center' else
           [add(scale(3,f),a),sub(scale(3,f),a),add(scale(3,f),b),sub(scale(3,f),b)])
    print(kind,sorted(map(norm,forms)))
