from math import gcd
from itertools import permutations
from fractions import Fraction
def normalize(x):
    g=gcd(*x)
    if not g:return None
    if x[-1]<0:g=-g
    return tuple(v//g for v in x)
def seed(n,j,k):
    # h=j/k, q=(3Nh³-1)/2
    a=3*n*j**3-k**3;b=2*k**3
    g=gcd(a,b);a//=g;b//=g
    v=(a**3-3*a*a*b+b**3,-a**3+3*a*a*b+6*a*b*b+2*b**3,3*a*b*(b+2*a))
    return normalize(tuple(x*k for x in v)+(3*j*b*(a+b)**2,))
def line(n,p,q):
    v=[p[i]*q[i] for i in range(4)]
    A=sum(v[i]*q[i] for i in range(3))-n*v[3]*q[3]
    B=sum(v[i]*p[i] for i in range(3))-n*v[3]*p[3]
    return normalize(tuple(A*x-B*y for x,y in zip(p,q)))
def on(n,p):
    return p and sum(x**3 for x in p[:3])==n*p[3]**3
def check_square_at(n,p):
    if not n:return False
    e=0
    while n%p==0:n//=p;e+=1
    return e%2==0 and (n%8==1 if p==2 else pow(n%p,(p-1)//2,p)==1)
def works_at(q,p):
    return q and q[-1] and all(check_square_at(q[i]*q[-1],p) for i in range(3))
perms=list(permutations(range(3)))
def perm(point,index):return tuple(point[i] for i in perms[index])+(point[3],)
if __name__=='__main__':
    from ryley import point
    for n in [1,2,3,794,131944506981915861938433]:
        for j in range(-8,9):
            if not j:continue
            for k in range(1,9):
                v=seed(n,j,k)
                assert on(n,v)
                w=point(n,Fraction(n*j,k));assert tuple(Fraction(z,v[3]) for z in v[:3])==w
                t=line(n,seed(n,3,7),perm(v,3));assert not t or on(n,t)
    print('exact agreement on all chart examples')
