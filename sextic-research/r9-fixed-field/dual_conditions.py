"""Two ordinary 2-isogeny descents, retaining the single common global class."""
from fractions import Fraction
from math import gcd
from multiples import add
from target import seeds
from sympy import primerange
from places import polys

a,b,d=132,103,2
S=12
A=9*d*a*a
B=6*d*a**4//S**2
C=A*d*(a**6+32*b**6)//S**4
D=B*B-4*C
assert D==-2**5*11**2*103**6
t=Fraction(216,7)
K=Fraction(408444337,7**3)
P=(A*t*t/S**2,4*d*A*t*K/S**3)
assert P[1]**2==P[0]*(P[0]**2+B*P[0]+C)
opts=[1,-1]
for p in (2,11,103):opts.extend([k*p for k in opts[:]])
for p,e in [(2,13),(3,7),(11,3),(103,2)]:
    mod=p**e
    squares={z*z%mod for z in range(mod)}
    for k in opts[:]:
        def ok(u,v):return (k*u**4-2*B*u*u*v*v+(D//k)*v**4)%mod in squares
        if not any(ok(u,1) for u in range(mod)) and not any(ok(1,v) for v in range(0,mod,p)):
            opts.remove(k)
assert set(opts)=={1,-2,103,-206},opts
def ff(B,C,p):
    yy={}
    for y in range(p):yy.setdefault(y*y%p,[]).append(y)
    return [None]+[(x,y) for x in range(p) for y in yy.get(x*(x*x+B*x+C)%p,[])]
def hom(q,p):
    if q is None or q[0]==0:return None
    x,y=q
    return y*y*pow(4*x*x,-1,p)%p,y*(D-x*x)*pow(8*x*x,-1,p)%p
def inspect(p,N,k):
    def mod(q):return q.numerator*pow(q.denominator,-1,p)%p
    PP=tuple(map(mod,P));T=ff(-2*B,D,p)
    H={32*N*u**6%p for u in range(p)}
    def fits(q):
        if q is None:return 1 in H
        u=(q[0]*S**2)*pow(A,-1,p)%p
        f=(a*a+u)*(a**4+14*a*a*u+u*u)+32*b**6
        return f%p in H
    allowed=set()
    for q in T:
        v=1 if q is None else (q[0] or D)
        if pow(v*k%p,(p-1)//2,p)==1:
            z=hom(q,p)
            assert z is None or (z[1]**2-z[0]*(z[0]**2+B*z[0]+C))%p==0
            allowed.add(add(PP,z,B,C,p))
    return len(T),len(allowed),sum(map(fits,allowed))
if __name__=='__main__':
    print('Global dual classes',opts)
    for i in (71,193):
        N=seeds[i][0]
        for k in (1,103):
            for p in primerange(5,1000):
                if (P[0].denominator*P[1].denominator*C*D*A*103)%p==0:continue
                group,size,num=inspect(p,N,k)
                if not num:
                    print('seed',i,'global class',k,'prime',p,'#dual',group,'#coset',size,'allowed',num)
                    break
            else: print('seed',i,'global class',k,'still survives')
