"""A rational cubic lift through the boundary with two prescribed square jets."""
from dataclasses import dataclass
from fractions import Fraction as F
from math import gcd, isqrt
from itertools import permutations
from homogeneous import check_square_at

@dataclass(frozen=True)
class Jet:
    x:F
    a:F=F(0)
    b:F=F(0)
    def __add__(self,y):
        y=jet(y);return Jet(self.x+y.x,self.a+y.a,self.b+y.b)
    __radd__=__add__
    def __neg__(self):return Jet(-self.x,-self.a,-self.b)
    def __sub__(self,y):return self+(-jet(y))
    def __rsub__(self,y):return jet(y)+(-self)
    def __mul__(self,y):
        y=jet(y);return Jet(self.x*y.x,self.a*y.x+self.x*y.a,self.b*y.x+self.x*y.b)
    __rmul__=__mul__
    def inv(self):return Jet(1/self.x,-self.a/self.x**2,-self.b/self.x**2)
    def __truediv__(self,y):return self*jet(y).inv()
    def __rtruediv__(self,y):return jet(y)*self.inv()
    def __pow__(self,n):
        assert n>=0
        if not n:return jet(1)
        return Jet(self.x**n,n*self.x**(n-1)*self.a,n*self.x**(n-1)*self.b)
def jet(y):return y if isinstance(y,Jet) else Jet(F(y))
def curve(n,h):
    q=(3*n*h**3-1)/2
    den=3*h*(q+1)**2
    X=q**3-3*q*q+1;Y=-q**3+3*q*q+6*q+2;Z=3*q*(1+2*q)
    return tuple(v/den for v in (X,Y,Z))
def chord(n,p,q):
    A=sum(x*y*y for x,y in zip(p,q))-n;B=sum(x*x*y for x,y in zip(p,q))-n
    return tuple((A*x-B*y)/(A-B) for x,y in zip(p,q))
def source(n,h,k,ix):
    q=curve(n,k);return chord(n,curve(n,h),[q[i] for i in ix])
def through(n,p,h,k,H,K,ix):
    anchor=source(n,H,K,ix)
    return chord(n,chord(n,p,anchor),source(n,h,k,ix))
def select():
    opts=[]
    for H in [F(1),F(-1),F(1,2),F(-1,2)]:
        for K in [F(2),F(-2),F(3),F(-3),F(1,3)]:
            for ix in permutations(range(3)):
                try:
                    R=through(F(1),(F(1),F(0),F(0)),Jet(H,F(1),F(0)),Jet(K,F(0),F(1)),H,K,ix)
                except ZeroDivisionError:continue
                x,y,z=R;assert (x.x,y.x,z.x)==(1,0,0)
                det=y.a*z.b-y.b*z.a
                if not det:continue
                alpha=(z.b-4*y.b)/det;beta=(4*y.a-z.a)/det
                assert y.a*alpha+y.b*beta==1 and z.a*alpha+z.b*beta==4
                size=sum(max(abs(f.numerator),f.denominator).bit_length() for f in (alpha,beta))
                opts.append((size,H,K,ix,alpha,beta,det))
    return min(opts)
def lift(t,setup):
    _,H,K,ix,alpha,beta,_=setup
    n=1-65*t**12
    v=through(n,(F(1),-t**4,-4*t**4),H+alpha*t*t,K+beta*t*t,H,K,ix)
    assert sum(x**3 for x in v)==n
    return v
def rational_square(x):return x>0 and isqrt(x.numerator)**2==x.numerator and isqrt(x.denominator)**2==x.denominator
if __name__=='__main__':
    from math import prod
    from sympy import primerange
    setup=select();print('chosen chart',setup,flush=True)
    n=F(794);P=(F(1),F(4),F(9));_,H,K,ix,*_=setup
    assert through(n,P,H,K,H,K,ix)==P
    for primes in [[2,3,5,7],[int(p) for p in primerange(2,101)]]:
        m=prod(primes)**6;t=F(m,m*m+1);v=lift(t,setup)
        assert all(x>0 and all(check_square_at(x.numerator*x.denominator,p) for p in primes) for x in v)
        print('positive exact cubic point; square at',len(primes),'primes through',max(primes),'numerator/denominator bits',[(x.numerator.bit_length(),x.denominator.bit_length()) for x in v], 'global squares',[rational_square(x) for x in v],flush=True)
