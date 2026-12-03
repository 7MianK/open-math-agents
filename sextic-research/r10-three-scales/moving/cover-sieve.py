"""Additional Hasse-principle failures from all 2-Selmer classes on high-rank gaps."""
from collections import Counter
from fractions import Fraction
from math import gcd, prod
import json
from parity import ROOT,inputs,primes,norm,cube_ratio,pair_examples,group,allowed,val

def evaluate(poly,a,b,k):
    den,co=poly
    return Fraction(sum(n*a**i*b**(k-i) for i,n in enumerate(co)),den)
def valuation(x,p):
    return val(x.numerator,p)-val(x.denominator,p)
def square_padic(x,p):
    if x==0:return False
    a=x.numerator;b=x.denominator;i=val(a,p);j=val(b,p)
    if (i-j)%2:return False
    mod=8 if p==2 else p
    u=(a//p**i)*pow(b//p**j,-1,mod)%mod
    return u==1 if p==2 else pow(u,(p-1)//2,p)==1

def char_from_eta(v,p):
    if p==3:return 3 if v>=0 else 1
    assert v!=0 and (v>=0 or v%3==0)
    return 3 if v>=2 else 7 if v==1 else 5 if v==-3 else 1

def wild_example(cv,p,n):
    for h in range(1,80):
        for a,b in [(i,h) for i in range(-h,h+1)]+[(h,i) for i in range(1,h)]+[(-h,i) for i in range(1,h)]:
            if gcd(a,b)!=1:continue
            R=evaluate(cv[0],a,b,4)
            if not square_padic(R,p):continue
            B=evaluate(cv[2],a,b,6)
            return char_from_eta(valuation(B,p)-3*(valuation(R,p)//2)-val(36*n,p),p)
    return None

def wild_points(row,p,covers,n):
    *_,cc,dd,c,d,t=row
    if not cube_ratio(2,t,p):return None
    k=5 if p==2 else 4; m=p**k;c=norm(c,cc,p);d=norm(d,dd,p)
    plus=any(cube_ratio(c*x**6+d*y**6,2*t,p) for x,y in pair_examples(p,k,c%m,d%m).values())
    classes=[wild_example(cv,p,n) for cv in covers]
    if None in classes:return None
    return {a for a in range(1<<len(covers)) if prod(c for j,c in enumerate(classes) if a>>j&1)%8 in ({1,3} if plus else {3})}

def modval(v,p):
    return v.numerator*pow(v.denominator,-1,p)%p
def finite_cover(cv,q,scale,E):
    for x in range(q):
        R=evaluate(cv[0],x,1,4)
        if R.denominator%q==0:continue
        r=modval(R,q)
        if not r:continue
        ys=[i for i in range(1,q) if i*i%q==r]
        if not ys:continue
        a=evaluate(cv[1],x,1,4);b=evaluate(cv[2],x,1,6)
        if a.denominator*b.denominator%q==0:continue
        y=ys[0]
        Q=(modval(a,q)*scale**2*pow(y,-2,q)%q,modval(b,q)*scale**3*pow(y,-3,q)%q)
        assert Q in E.points
        return Q
    return None

def tame_points(row,q,covers,scale):
    *_,cc,dd,c,d,t=row
    if t%q==0:return None
    c=norm(c,cc,q)%q;d=norm(d,dd,q)%q
    if not c or not d:return None
    a=allowed(q,c,d,t%q)
    if a is None:return None
    E,doubles,pt=group(q,t%q)
    good=frozenset(P for P,e in pt.items() if e in a)
    if len(good)==len(E.points):return None
    ps=[finite_cover(cv,q,scale,E) for cv in covers]
    if None in ps:return None
    sums=[None]
    for P in ps:sums=sums+[E.add(s,P) for s in sums]
    return {n for n,P in enumerate(sums) if any(E.add(P,R) in good for R in doubles)}

def run():
    from sympy import integer_nthroot
    selected={tuple(r[:5]) for r in json.loads((ROOT/'parity.json').read_text())}
    field={r[0]:r[1:] for r in map(json.loads,(ROOT/'parity-covers.jsonl').read_text().splitlines())}
    results=[];hist=Counter()
    for row in inputs():
        if tuple(row[:5]) not in selected:continue
        n0=abs(row[-1])
        if n0 not in field:continue
        n,covers=field[n0]
        if not n or not covers:continue
        scale,ok=integer_nthroot(n0//n,3);assert ok and int(scale)**3*n==n0
        active=set(range(1<<len(covers)));cuts=[]
        for p in [2,3]+[q for q in primes(179) if q>3]:
            A=wild_points(row,p,covers,n) if p<=3 else tame_points(row,p,covers,int(scale))
            if A is None:continue
            if active&A!=active:
                cuts.append([p,sorted(A)]);active&=A
            if not active:break
        if not active:
            results.append([*row[:5],cuts]);hist[len(covers)]+=1
    (ROOT/'selmer-excluded.json').write_text(json.dumps(results,separators=(',',':'))+'\n')
    print('additional all-height open-surface failures',len(results),'Selmer dimensions',dict(hist))
if __name__=='__main__':run()
