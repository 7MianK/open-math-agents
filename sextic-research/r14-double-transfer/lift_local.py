"""Refine open Q_p parameter balls, accounting for common reductions in the given projective map."""
from functools import cache
from collections import Counter
from math import gcd
from sympy import primerange
import sys,json
from transfer import ROOT
def valuation(n,p):
    e=0
    while n and n%p==0:n//=p;e+=1
    return e,n
@cache
def units(p):
    ss={pow(x,6,p) for x in range(p)}
    return {(a+b)%p for a in ss for b in ss}
def param(p,k,r,chart): # 0 impossible,1 all locally represented,2 more precision needed
    if p%4==1:return 1
    if r==0:return 2
    z,h=valuation(r,p);v=z if chart==0 else -z
    if v%6 not in ((0,1) if p==2 else (0,)):return 0
    prec=(3 if v%6==0 else 2) if p==2 else 2 if p==3 else 1
    if k-z<prec:return 2
    q=p**prec;u=h%q if chart==0 else pow(h,-1,q)
    return int(u==1 if p==2 else u in ((1,2) if p==3 else units(p)))
def square(p,q,k,polys,r):
    v=[]
    known=True
    for f in polys:
        w=0
        for a in reversed(f):w=(w*r+a)%q
        if not w:known=False;continue
        e,h=valuation(w,p);prec=min(k-e,3) if p==2 else 1;v.append((e,h,prec))
        if p==2 and prec<3:known=False
    for j,(e,h,l) in enumerate(v):
        for f,u,m in v[:j]:
            if (e-f)%2:return 0
            if p==2:
                if (u-h)%(2**min(l,m)):return 0
            elif pow(u*h%p,(p-1)//2,p)!=1:return 0
    return 1 if known and len(v)==3 else 2
def screen(p,P,maxk=24):
    d=max(map(len,P))-1;P=[f+[0]*(d+1-len(f)) for f in P]
    polys=[P,[f[::-1] for f in P]];tested=0
    stack=[(r,1,0) for r in range(p)]+[(0,1,1)]
    while stack:
        r,k,c=stack.pop();q=p**k;tested+=1
        pars=param(p,k,r,c)
        if not pars:continue
        sq=square(p,q,k,polys[c],r)
        if not sq:continue
        if sq==1 and pars==1:return ['open',c,r,k,tested]
        if k>=maxk:return ['undecided',c,r,k,tested]
        # Visit nonzero, low precision angular classes first, to avoid following a zero boundary forever.
        stack.extend((r+j*q,k+1,c) for j in range(p))
    return ['empty',tested]
if __name__=='__main__':
    ind=list(map(int,sys.argv[1:])) or [-10,11]
    rs=dict(map(json.loads,(ROOT/'segre-indices.jsonl').read_text().splitlines()))
    for n in ind:
        out=[]
        for p in [2,3,7]+[int(x) for x in primerange(5,500) if x!=7]:
            r=screen(p,rs[n]);out.append([p,r])
            if r[0]=='empty':break
        print(n,'first',out[:3],'empty/undecided',[(p,x) for p,x in out if x[0]!='open'],flush=True)
        (ROOT/f'segre-deep-{n}.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
