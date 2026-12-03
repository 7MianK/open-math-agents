"""A concrete unramified cubic character for the slope 481417/688744."""
from math import prod
from sympy import Poly, Symbol, discriminant, isprime, kronecker_symbol, resultant

def verify():
    x,y=map(Symbol,('x','y'))
    a,b=481417,688744
    N=131944506981915861938433
    c=a*a+2*b*b
    D=-4*c
    p1,p2,p3=103,13033379,32762407735103
    primes=(2,3,7,251,p1,p2,p3,393499640987)
    assert all(isprime(p)for p in primes)
    assert c==3*393499640987 and c%4==1 and N==3*p1*p2*p3 and b==2**3*7**3*251
    f=x**3-232311*x-165058848
    assert all(int(f.subs(x,t))%103 for t in range(103))
    assert discriminant(f,x)==381**2*D
    fbeta=(y**3+y**2-32991*y-457524327)
    assert Poly(resultant(f,381*y-(x*x-27*x-155001),x),y)==Poly(381**3*fbeta,y)
    for p,roots in ((p2,(4644914,9556550,11865294)),
                    (p3,(5880012371373,29005751488738,30639051610095))):
        assert Poly(f,x,modulus=p)==Poly(prod(x+r for r in roots),x,modulus=p)
        assert len(set(roots))==3
    assert [kronecker_symbol(D,p) for p in (7,251,p1,p2,p3)]==[-1,-1,1,1,1]
    print('Cubic field discriminant',D,'equals the fundamental quadratic discriminant.')
    print('103 is inert in the cubic field; both other split support primes split completely.')
    print('The resulting unramified cubic character excludes slope 481417/688744.')

if __name__=='__main__':verify()
