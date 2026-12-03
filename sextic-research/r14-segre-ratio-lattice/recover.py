"""Search complete rectangles in congruence lattices, then reconstruct any solution over Q."""
from fractions import Fraction
from itertools import combinations
from sympy import integer_nthroot
from math import gcd,prod,isqrt
import json,sys
from build import gp,ROOT,factors
def intervals(M,r,Z):
    a,b,c,e=M,0,r,1
    while True:
        h=a*a+b*b;hh=c*c+e*e
        if hh<h:a,b,c,e,h=c,e,a,b,hh
        k=a*c+b*e
        if 2*abs(k)<=h:break
        n=(2*k+h)//(2*h);c,e=c-n*a,e-n*b
    if a*e-b*c<0:c,e=-c,-e
    assert a*e-b*c==M
    bounds=[a*v-b*u for u,v in [(1,1),(1,Z),(Z,Z)]]
    for j in range(-(-min(bounds)//M),max(bounds)//M+1):
        lo=None;hi=None;ok=True
        # u>=1, v-u>=0, v<=Z.
        for g,k in [(a,1-c*j),(b-a,(c-e)*j),(-b,e*j-Z)]:
            if g>0:
                t=-(-k//g);lo=t if lo is None else max(lo,t)
            elif g<0:
                t=k//g;hi=t if hi is None else min(hi,t)
            elif k>0:ok=False;break
        if not ok or lo is None or hi is None or hi<lo:continue
        if j==0:
            for h in (-1,1):
                if lo<=h<=hi:yield a*h,b*h
        else:
            u=a*lo+c*j;v=b*lo+e*j
            for n in range(hi-lo+1):yield u+a*n,v+b*n
def select(fac,cap):
    best=(1,[])
    for n in range(1,len(fac)+1):
        for part in combinations(fac,n):
            if prod(gcd(6,p-1) for p,e in part)>cap:continue
            M=prod(p**e for p,e in part)
            if M>best[0]:best=M,part
    return best
def lookup(k,fac,cap,beta,roots):
    M,part=select(fac,cap);R=[0];mid=1
    for p,e in part:
        vs=roots[p][:]
        m=p
        for a in range(1,e):
            vs=[v+m*(-((v**6+1)//m)*pow(6*v**5,-1,p)%p) for v in vs];m*=p
        assert all((v**6+1)%m==0 for v in vs)
        R=[r+mid*((s-r)*pow(mid,-1,m)%m) for r in R for s in vs];mid*=m
    assert mid==M
    Z=beta*isqrt(M);other=sorted([(p,p**e) for p,e in fac if (p,e) not in part],reverse=True)
    tested=0;exact=0;hits=[]
    for r in R:
        for u,v in intervals(M,r,Z):
            tested+=1
            if any((pow(u,6,m)+pow(v,6,m))%m for p,m in other):continue
            if gcd(u,v)!=1:continue
            h=u**6+v**6
            if h%k:continue
            exact+=1
            q,b=integer_nthroot(h//k,6)
            if b:hits.append([u,v,int(q)])
    return dict(M=M,root_count=len(R),height=Z,vectors=tested,exact=exact,hits=hits)
def search(cap,beta,control=False):
    if control:
        rows=[]
        for a,b in [(44,117),(999983,1000003),(1,1)]:
            n=a**6+b**6;f=next(iter(factors([n]).values()));c=prod(p**(e//6) for p,e in f.items())
            rows.append([a,b,1,1,n//c**6,[(p,e%6) for p,e in f.items() if e%6],0])
    else:rows=json.loads((ROOT/'models.json').read_text())
    primes=sorted({p for *_,fac,rc in rows for p,e in fac});roots=dict(zip(primes,gp([f'print(Vec(lift(polrootsmod(x^6+1,{p}))));' for p in primes]),strict=True))
    out=[]
    for f,e,a,b,k,fs,_ in rows:
        fac=list(map(tuple,fs));o=lookup(k,fac,cap,beta,roots);o.update(f=f,e=e,a=a,b=b,k=k)
        if control:
            assert any((u,v)==(f,e) for u,v,q in o['hits']),(f,e,o)
        elif o['hits']:
            S=a**6+b**6;D=f**6-e**6
            for u,v,q in o['hits']:
                z6=Fraction(D,S*(u**6+v**6));zN,s1=integer_nthroot(z6.numerator,6);zD,s2=integer_nthroot(z6.denominator,6)
                assert s1 and s2
                z=Fraction(zN,zD);bases=[Fraction(e),z*a*u,z*b*u,z*a*v,z*b*v];assert sum(t**6 for t in bases)==f**6
                print('IDENTITY',bases,f,flush=True)
        out.append(o)
    path=ROOT/('controls.json' if control else 'search.json');path.write_text(json.dumps(out,separators=(',',':'))+'\n')
    print(len(out),'models;',sum(o['vectors'] for o in out),'vectors;',sum(len(o['hits']) for o in out),'hits;', min(o['height'] for o in out),max(o['height'] for o in out),'height extrema')
if __name__=='__main__':search(int(sys.argv[1]),int(sys.argv[2]),len(sys.argv)>3)
