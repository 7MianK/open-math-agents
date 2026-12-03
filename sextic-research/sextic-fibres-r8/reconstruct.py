#!/usr/bin/env python3
"""Recover rational directions by CRT and continued fractions, then test exact sixth powers."""
import argparse
from functools import cache
import json
import math
from pathlib import Path
from sympy import factorint,integer_nthroot,nthroot_mod

ROOT=Path(__file__).parent

@cache
def roots_at(p,e,h):
    m=p**e
    if p<=3:
        return tuple(x for x in range(m) if (x**6+h)%m==0)
    roots=[int(x) for x in nthroot_mod(-h%p,6,p,all_roots=True)]
    assert len(roots)==math.gcd(6,p-1) if roots else pow(-h%p,(p-1)//math.gcd(6,p-1),p)!=1
    pj=p
    for j in range(1,e):
        roots=[x+pj*(-((x**6+h)//pj)*pow(6*x**5%p,-1,p)%p) for x in roots]
        pj*=p
    assert all(0<=x<m and (x**6+h)%m==0 for x in roots)
    return tuple(roots)

def modular_roots(factors,h):
    M=1;roots=[0]
    for p,e in factors.items():
        if h%p==0:continue
        q=p**e;next_roots=roots_at(p,e,h%q)
        inv=pow(M%q,-1,q)
        roots=[x+M*((r-x)*inv%q) for x in roots for r in next_roots]
        M*=q
    assert len(set(roots))==len(roots) and all((x**6+h)%M==0 for x in roots)
    return M,roots

def directions(M,roots):
    result=set()
    for a in roots:
        U,V=a,M
        p0,p1=0,1
        q0,q1=1,0
        while V:
            k,rem=divmod(U,V)
            U,V=V,rem
            p0,p1=p1,k*p1+p0
            q0,q1=q1,k*q1+q0
            s=q1;r=a*s-M*p1
            if r>0 and 2*r*s<M and math.gcd(r,s)==1:
                result.add((r,s))
    return result

@cache
def factorization(n):
    return {int(p):int(e) for p,e in factorint(n).items()}

def search(row):
    f,n,a,b,h=row
    fac=factorization(n)
    c=math.prod(p**(v//6) for p,v in fac.items())
    reduced={p:v%6 for p,v in fac.items() if v%6}
    n0=n//c**6
    M,roots=modular_roots(reduced,h)
    rs=directions(M,roots)
    hits=[]
    for r,s in rs:
        sixth,rem=divmod(r**6+h*s**6,n0)
        if rem:continue
        u,exact=integer_nthroot(sixth,6);u=int(u)
        if exact:
            assert (c*r)**6+(a*c*s)**6+(b*c*s)**6==n*u**6
            hits.append([r,s,u,c])
    bound=int(integer_nthroot((h*M**6-1)//(16*n0*n0),12)[0])
    return dict(f=f,n=n,a=a,b=b,h=h,sixth_content_root=c,modulus=M,
                root_count=len(roots),directions=len(rs),max_u_certified=bound,
                common_denominator_bound=bound//c,hits=hits)

def controls():
    h=5**6+44**6
    rows=[(0,164634914,5,44,h),(0,17**6+(1+2**6)*29**6,1,2,1+2**6)]
    checked=[search(row) for row in rows]
    assert any(r==117 and s==1 and c*5==u for r,s,u,c in checked[0]['hits'])
    assert any(r==17 and s==29 and u==c for r,s,u,c in checked[1]['hits'])
    trials=0
    for M in range(2,100):
        for zeta in range(1,M):
            if math.gcd(M,zeta)>1:continue
            brute={(r,s) for r in range(1,M) for s in range(1,(M-1)//(2*r)+1)
                   if math.gcd(r,s)==1 and (r-zeta*s)%M==0}
            assert directions(M,[zeta])==brute
            trials+=1
    return dict(modular_checks=trials,positive_cases=checked)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path)
    args=p.parse_args()
    rows=json.loads(args.source.read_text())['survivors']
    print(json.dumps(dict(cases=[search(r) for r in rows],controls=controls()),separators=(',',':')))
