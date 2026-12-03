from fractions import Fraction as F
from itertools import permutations
from math import isqrt
def point(n,d):
    d=F(d);h=3*d**3+n*n
    j=9*d**6-30*n*n*d**3+n**4
    if not d or not h:return None
    y=-j/(6*n*d*h);s=12*n**3*d**2/h**2
    z=6*n*d**2*(3*d**3-n*n)/h**2
    p=(s-y,y,z)
    assert sum(x**3 for x in p)==n
    return p
def chord(p,q):
    d=[b-a for a,b in zip(p,q)]
    a=sum(x**3 for x in d);b=3*sum(x*dx**2 for x,dx in zip(p,d))
    if not a:return None
    t=-b/a-1
    return tuple(x+t*dx for x,dx in zip(p,d))
def square(x):
    return x>0 and isqrt(x.numerator)**2==x.numerator and isqrt(x.denominator)**2==x.denominator
def v3(x):
    if not x:return None
    v=0
    while x%3==0:x//=3;v+=1
    return v,x%3
def can_square_quot(n,d):
    if n==0:return True
    a,b=v3(n),v3(d)
    return (a[0]-b[0])%2==0 and a[1]==b[1]
def ryley_3adic(a,b):
    h=a**3-3*a*a*b+b**3;k=-a**3+3*a*a*b+6*a*b*b+2*b**3;g=3*a*b*(b+2*a)
    if not g:return False
    return can_square_quot(h,g) and can_square_quot(k,g)
if __name__=='__main__':
    from math import gcd
    for a in range(-300,301):
        for b in range(1,301):
            if gcd(a,b)==1: assert not ryley_3adic(a,b)
    for n in [1,2,5,65,795,108578]:
        for d in [F(2,3),F(1,2),F(-1,3),F(7,3),F(36)]:
            p=point(n,d);assert p
            for s in permutations(point(n,3*d)):
                q=chord(p,s)
                if q:assert sum(x**3 for x in q)==n
    print('3-adic obstruction checked on all reduced a/b in +/-300 by 300; rational cubic identities and chords passed')
