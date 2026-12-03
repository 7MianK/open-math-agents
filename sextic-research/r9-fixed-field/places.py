from target import gp_run, pdir, seeds, simple, potential
import sympy, math
from fractions import Fraction
import json
from functools import lru_cache

def eu(n,p):
    a=0
    while n%p==0:n//=p;a+=1
    return a,n

def kth(n,den,p,k):
    if n==0:return True
    v,u=eu(n,p);v0,u0=eu(den,p)
    if (v-v0)%k:return False
    if p==2:m=8
    elif p==3:m=9 if k==6 else 3
    else:m=p
    u=u*pow(u0,-1,m)%m
    return u==1 if p in (2,3) else pow(u,(p-1)//math.gcd(k,p-1),p)==1
def polys(d,a,b,c,h):
    aa=(a*h)**2; cc=c*c
    F=(aa+cc)*(aa*aa+14*aa*cc+cc*cc)+32*(b*h)**6
    G=d*(a*a*(aa+3*cc)**2+32*b**6*h**4)
    return F,G
def sqr_at(d,a,b,n,c,h,p):
    F,G=polys(d,a,b,c,h)
    return kth(F,32*n,p,6) and kth(G,1,p,2)

def allgood(d,a,b,n,pr):
    x=sympy.Symbol('x')
    F,G=polys(d,a,b,x,1)
    bad={2,3,*pr}
    for t in (sympy.discriminant(F,x),sympy.discriminant(G,x),sympy.resultant(F,G,x),d,a,b):
        bad.update(map(int,sympy.factorint(t)))
    bad.discard(-1)
    certified={}
    for p in sorted(bad|set(sympy.primerange(2,3845))):
        if p in bad and p>3:
            # Smooth zero of the sextic gives a point with Z=0 and lifts with nonzero Z.
            rs=gp_run([f'print(Vec(lift(polrootsmod({str(F).replace("**","^")},{p}))));'])[0]
            for r in rs:
                if int(sympy.diff(F,x).subs(x,r))%p and kth(int(G.subs(x,r)),1,p,2) and int(G.subs(x,r))%p:
                    certified[p]=['zero',r]
                    break
        if p in certified:continue
        for c,h in [(1,0)]+[(j,1) for j in range(min(4000,p*100 if p in bad else p))]+[(1,p*j) for j in range(1,min(100,p*5))]:
            if sqr_at(d,a,b,n,c,h,p):
                certified[p]=[c,h]
                break
        if p not in certified:
            return p,None
    return None,certified
if __name__=='__main__':
    raw=simple()
    live=potential(raw)
    for k,i in live:
        d,a,b,*_=raw[k]; n,pr,es=seeds[i]
        if (d,a,b)==(19,3,1):continue
        p,cert=allgood(d,a,b,n,pr)
        print((d,a,b,i),p if p else 'Certified EVERYWHERE',flush=True)
        if cert:
            (pdir/f'everywhere-{d}-{a}-{b}-{i}.json').write_text(json.dumps(cert)+'\n')
