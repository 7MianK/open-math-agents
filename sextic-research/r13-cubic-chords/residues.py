"""Exact finite-field images for the Ryley secant chart. Poles always survive."""
from fractions import Fraction as F
from sympy import primerange
from arc import select

def field(n,p):
    return (n.numerator*pow(n.denominator,-1,p))%p
def table(p,setup):
    _,H,K,ix,al,be,_=setup
    try:H,K,al,be=(field(v,p) for v in (H,K,al,be))
    except ValueError:return None
    inv=[None]+[pow(i,-1,p) for i in range(1,p)]
    def curve(n,h):
        q=(3*n*pow(h,3,p)-1)*inv[2]%p
        d=inv[3*h*(q+1)**2%p]
        if d is None:return None
        return tuple(x*d%p for x in (q**3-3*q*q+1,-q**3+3*q*q+6*q+2,3*q*(1+2*q)))
    def line(n,v,w):
        if v is None or w is None:return None
        a=(sum(x*y*y for x,y in zip(v,w))-n)%p;b=(sum(x*x*y for x,y in zip(v,w))-n)%p
        d=inv[(a-b)%p]
        if d is None:return None
        return tuple((a*x-b*y)*d%p for x,y in zip(v,w))
    def source(n,h,k):
        v,w=curve(n,h),curve(n,k)
        return line(n,v,tuple(w[i] for i in ix)) if w else None
    sq={i*i%p for i in range(p)}
    allowed=set();nonsing=0
    for t in range(p):
        r=t*t%p;n=(1-65*pow(r,6,p))%p
        v=(1,-r*r%p,-4*r*r%p)
        out=line(n,line(n,v,source(n,H,K)),source(n,(H+al*r)%p,(K+be*r)%p))
        if out is None:allowed.add(t);continue
        assert (sum(x**3 for x in out)-n)%p==0
        nonsing+=1
        if all(x in sq for x in out):allowed.add(t)
    assert 0 in allowed
    return allowed,nonsing
if __name__=='__main__':
    setup=select();curves=[]
    for p in primerange(5,1200):
        row=table(int(p),setup)
        if row is not None:
            allow,ns=row
            if len(allow)<p:curves.append((len(allow)/p,int(p),sorted(allow)))
    curves.sort()
    with open('moduli.txt','w') as out:
        for _,p,ls in curves:print(p,len(ls),*ls,file=out)
    print('restrictive primes',len(curves),'strongest',[(p,len(ls)) for _,p,ls in curves[:12]])
