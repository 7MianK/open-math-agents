"""Necessary square/sixth-power conditions on the single remaining explicit 2-cover."""
from functools import lru_cache,reduce
from pathlib import Path
import json,math,sys,itertools
from sympy import Poly,symbols,primerange,factorint
from sieve import ROOT,A,aa,bb,rows
u=symbols('u')
N=rows[3][0];K=32*N
C=aa**6+32*bb**6
def forms():
    maps=json.loads((ROOT/'maps.jsonl').read_text().splitlines()[1])
    r,h,w=maps
    R=sum(c*u**i for i,c in enumerate(r));H=sum(c*u**i for i,c in enumerate(h));D=A*R
    ff=H**3+15*aa*aa*H*H*D+15*aa**4*H*D**2+C*D**3
    pol=[(R,4,2),(A*H,4,2),(K**5*A**3*ff,12,6)]
    return [(list(reversed([int(v) for v in Poly(f,u).all_coeffs()]))+[0]*(deg-Poly(f,u).degree()),k) for f,deg,k in pol]
FS=forms()
def vp(z,p):
    if z==0:return 999999
    e=0
    while z%p==0:e+=1;z//=p
    return e
@lru_cache(None)
def powers(p,e,k):return {pow(j,k,p**e) for j in range(p**e)}
def poly(v,x,m):
    y=0
    for c in reversed(v):y=(y*x+c)%m
    return y
def norm(fs,p):
    g=min(vp(c,p) for c in fs);return [c//p**g for c in fs],g
def loc(v,k,e,p):
    """Does the residue v mod p^e admit a k-th power lift?"""
    s=vp(v,p)
    if s>=e:return True
    if s%k:return False
    prec=3 if p==2 else (2 if p==3 and k==6 else 1)
    n=min(e-s,prec);m=p**n
    unit=(v//p**s)%m
    if p<=3:return unit in powers(p,n,k)
    return pow(unit,(p-1)//math.gcd(p-1,k),p)==1
def calc(p,limit=6,cap=20000):
    # Coordinates at infinity in the second chart (1:p*y).
    charts=[[(v,k) for v,k in FS],[(list(reversed(v)),k) for v,k in FS]]
    stack=[(0,0),(1,0)]
    data=[]
    for e in range(1,limit+1):
        m=p**e;old=m//p;new=[]
        nf=[[(*norm(v,p),k) for v,k in ff] for ff in charts]
        for chart,r in stack:
            for t in range(1 if chart and e==1 else p):
                z=r+old*t;ok=True
                for v,g,k in nf[chart]:
                    h=poly(v,z,m)
                    if not loc(p**(g%k)*h,k,e+g%k,p):ok=False;break
                if ok:new.append((chart,z))
            if len(new)>cap:return data+[len(new)],None
        stack=new;data.append(len(stack))
        if not stack:return data,[]
    return data,stack
if __name__=='__main__':
    order=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,103]
    for p in order:
        data,r=calc(p,10 if p<10 else 4,2500)
        print(p,data,flush=True)
