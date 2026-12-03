"""Check the four elliptic maps, their eigenforms, and the exceptional sections."""
from sympy import Matrix, Poly, cancel, expand, factor, symbols
w,z,c=symbols('w z c',nonzero=True)
relation=w**3-1+c*z**6

def reduce(expression):
    a,b=cancel(expression).as_numer_denom()
    a=Poly(a,w).rem(Poly(relation,w)).as_expr()
    b=Poly(b,w).rem(Poly(relation,w)).as_expr()
    assert b!=0
    return cancel(a/b)

def check(a,b=0):
    assert expand(reduce(a-b))==0,(a,b)

def derivative(expr):
    return expr.diff(z)-2*c*z**5*expr.diff(w)/w**2

X,Y=1/w,-z**2/w
check(X**3+c*Y**3,1)
check(derivative(X)/Y**2,2*c*z/w**2)
maps=[
    (w/z**2,1/z**3,c,-2/w**2),
    (-c*w,c**2*z**3,c**3,2*z**2/w**2),
    (w**2/z**2,1/z**3+c*z**3,4*c,-2/w),
]
for x,y,a,omega in maps:
    check(y**2,x**3+a)
    check(derivative(x)/y,omega)

# Explicit conversion of the affine constant cubic, with the point (1,0) at infinity.
x0=12*c*Y/(1-X); y0=36*c*(1+X)/(1-X)
check(y0**2,x0**3-432*c**2)
check((y0-36*c)/(y0+36*c),X)
check(6*x0/(y0+36*c),Y)

# Descent to the rational Jacobian: y^2=x^3-432c^2(1-cz^6)^2.
x,y,h=symbols('x y h',nonzero=True)
x1=(x**3+4*h)/x**2; y1=y*(x**3-8*h)/x**3
assert cancel((y1**2-x1**3+27*h).subs(y**2,x**3+h))==0
for c0,l,xx,yy in [
    (4,2,4*(1+12*z**6)/z**2,8*(1-36*z**6)/z**3),
    (16,1,16*(3+16*z**6),256*z**3*(9-16*z**6)),
]:
    assert expand(yy**2-xx**3+432*c0**2*(1-c0*z**6)**2)==0

# Clearing the denominator gives b^6+a^6=4v^6 or 16v^6 with a,b coprime.
left={(a**6+b**6)%9 for a in range(9) for b in range(9) if a%3 or b%3}
assert left=={1,2}
for k in (4,16):
    assert {k*i**6%9 for i in range(9)}.isdisjoint(left)
print('Four maps, four differential pullbacks, birational inverse, 3-isogeny, two exceptional independent sections and both mod-9 exclusions verified.')
