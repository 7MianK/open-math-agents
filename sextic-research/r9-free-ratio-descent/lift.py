"""Recover positive points from simultaneous cubic, cubic, and quadratic forms."""
from math import gcd,isqrt,log
from fractions import Fraction as F
from functools import lru_cache
from sympy import integer_nthroot,primerange
import json
from descent_ratio import ROOT
def rroot(n,k):
    if n<0:
        if k%2==0:return None
        x=rroot(-n,k);return None if x is None else -x
    a,ok=integer_nthroot(n,k);return int(a) if ok else None
def frroot(f,k):
    a=rroot(f.numerator,k);b=rroot(f.denominator,k)
    return None if a is None or b is None else F(a,b)
def forms(r,j):
    A,B,t=r['reps'][j];d=r['D'];h=isqrt(r['H']//d)
    e=frroot(F(A*A+d*B*B,t*t*r['N']),3);assert e
    return ([t*t*z for z in (A,-3*d*B,-3*d*A,d*d*B)],
            [(h*t)**2*z for z in (B,3*A,-3*d*B,-d*A)],
            [e.numerator*e.denominator*z for z in (1,0,d)])
def poly(c,x,y):
    n=len(c)-1
    return sum(a*x**(n-i)*y**i for i,a in enumerate(c))
@lru_cache(None)
def residues(q,k):return {pow(n,k,q) for n in range(q)}
def projected(fs,p,e):
    q=p**e;cfs=[]
    for c in fs:
        k=len(c)-1;pk=p**k
        while all(u%pk==0 for u in c):c=[u//pk for u in c]
        cfs.append([u%q for u in c])
    # (x:1), plus (1:p*y), with some unit.
    return [(x,y) for x,y in [(x,1) for x in range(q)]+[(1,y) for y in range(0,q,p)]
            if all(poly(c,x,y)%q in residues(q,len(c)-1) for c in cfs)]
def solve(r,j,fs,x,y):
    h=isqrt(r['H']//r['D']);A,B,t=r['reps'][j]
    R,I,Z=(poly(c,x,y) for c in fs)
    cr,ci,sq=rroot(R,3),rroot(I,3),rroot(Z,2)
    if None in (cr,ci,sq) or ci==0:return None
    scale=F(ci,t*h);v=F(cr,t)/scale
    # v here is the cube root of the normalized real component z/t_physical.
    if v==0:return None
    sixth=F(r['N'])/(r['H']+v**6);w=frroot(sixth,6)
    assert w is not None, (x,y,v)
    X,Y,S=w*r['U'],w*r['V'],abs(w*v)
    assert X**6+Y**6+S**6==r['N']
    return [str(X),str(Y),str(S)]
def convergents(M,z):
    a,b=z,M;r0,r1=0,1;s0,s1=1,0
    while b:
        q,rem=divmod(a,b);a,b=b,rem
        r0,r1=r1,q*r1+r0;s0,s1=s1,q*s1+s0
        yield z*s1-M*r1,s1
def check(r,j,root_budget=512):
    fs=forms(r,j);good=[];tests=[(2,9),(3,6),(5,3),(7,3),(13,2),(19,2)]
    tests+=[(p,1) for p in primerange(5,201)]
    for p,e in tests:
        rr=projected(fs,p,e)
        if not rr:return dict(rep=j,empty=[p,e],hits=[])
        if e==1:good.append((p,rr))
    options=[]
    for k in (0,1,-1,2,-2):
        choose=[]
        for p,rr in good:
            if any((y+k*x)%p==0 for x,y in rr):continue
            v={x*pow(y+k*x,-1,p)%p for x,y in rr}
            choose.append((log(len(v))/log(p),-p,p,sorted(v)))
        choose.sort();nmod=1;budget=1;chosen=[]
        for _,__,p,rs in choose:
            if budget*len(rs)>root_budget:continue
            budget*=len(rs);nmod*=p;chosen.append((p,rs))
        options.append((isqrt((nmod-1)//(2*(1+abs(k)))),k,chosen))
    bound,k,chosen=max(options,key=lambda z:z[0]);M=1;rr=[0]
    for p,rs in chosen:
        inv=pow(M,-1,p)
        rr=[a+M*((b-a)*inv%p) for a in rr for b in rs];M*=p
    candidates=set()
    for z in rr:
        for x,yy in convergents(M,z):
            if 2*abs(x)*yy>=M:continue
            y=yy-k*x
            if gcd(x,y)!=1:continue
            if y<0:x,y=-x,-y
            candidates.add((x,y))
    hits=[]
    for x,y in sorted(candidates):
        w=solve(r,j,fs,x,y)
        if w:hits.append([x,y,w])
    return dict(rep=j,bound=bound,chart=k,modulus=M,roots=len(rr),primes=[p for p,rs in chosen],candidates=len(candidates),hits=hits)
if __name__=='__main__':
    for line in (ROOT/'wild3.jsonl').read_text().splitlines():
        s=json.loads(line);path=ROOT/('case-{}-{}-{}.json'.format(s['F'],s['U'],s['V']));r=json.loads(path.read_text())
        out=dict(F=r['F'],U=r['U'],V=r['V'],lifts=[check(r,j) for j in s['survivors']])
        print(json.dumps(out,separators=(',',':')),flush=True)
