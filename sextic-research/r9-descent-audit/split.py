"""Independently eliminate all 770 classes using split primes, both components, and a norm prime."""
from collections import Counter
from functools import cache
from itertools import product
from math import isqrt,gcd
from pathlib import Path
import json
from sympy import primerange,sqrt_mod
from reps import N,SOURCE,HERE,valuation

@cache
def power_sets(p):return {pow(i,3,p) for i in range(p)},{pow(i,6,p) for i in range(p)}

def unit_sig(r,p):
    assert r%p;return pow(r%p,(p-1)//3,p)

def actual_signature(g,j,t,d,r,p):
    # At P=(p,sqrt(-d)-r), lift sqrt(-d) one base-p digit at a time until the norm
    # product certifies enough precision to read both valuations and leading residues.
    vt,ut=valuation(t,p);prec=valuation(g*g+d*j*j,p)[0]+1
    m=p;u=r
    for _ in range(1,prec):
        u+=m*(-((u*u+d)//m)*pow(2*u,-1,p)%p);m*=p
    assert (u*u+d)%m==0
    out=[]
    for s in (u,-u):
        n=(g+j*s)%m;assert n
        v,n0=valuation(n,p);out.append(((v-vt)%3,unit_sig(n0*pow(ut,-1,p),p)))
    return tuple(out)

def symbols(a,b,d,p,ramified,n=N):
    cub,six=power_sets(p);c=a*a+2*b*b;l=2*n*b*b;h=isqrt(c//d);r=int(sqrt_mod(-d,p));D=h*r%p
    assert p%3==1 and p>3 and (b*c)%p and D
    nu,l0=valuation(l,p);out=set()
    if ramified:assert nu==1
    else:assert nu==0
    U2=unit_sig(2*b,p);L0=unit_sig(l0,p)
    # If x/z or y/z has a pole, both do and X³+Y³=a/b is integral. Then V/(2b)
    # is locally a cube; this imposes these two identical leading characters.
    if not ramified and n*pow(2,-1,p)%p in six:out.add(((0,U2),(0,U2)))
    t=a*pow(b,-1,p)%p
    for X in cub:
        Y=(t-X)%p
        if Y not in cub:continue
        vv=b*(X-Y)%p;A=(vv+D)%p;B=(vv-D)%p
        if A*B%p:
            if ramified:continue
            if (X*X+Y*Y+1)*pow(n,-1,p)%p not in six:continue
            out.add(((0,unit_sig(A,p)),(0,unit_sig(B,p))))
        else:
            if A:
                u=unit_sig(A,p);out.add(((0,u),(nu%3,L0*pow(u,-1,p)%p)))
            else:
                u=unit_sig(B,p);out.add(((nu%3,L0*pow(u,-1,p)%p),(0,u)))
    return r,sorted(out)

def apply(a,b,d,reps,ids,p,ramified):
    r,sigs=symbols(a,b,d,p,ramified)
    tags=[(i,actual_signature(*reps[i],d,r,p)) for i in ids]
    return [i for i,s in tags if s in sigs],r,sigs,tags

def verify(file):
    rec=json.loads(file.read_text());a,b,d=rec['a'],rec['b'],rec['d'];reps=rec['alphas'];c=a*a+2*b*b;ids=list(range(len(reps)));stages=[]
    for p in primerange(7,4001):
        if not ids:break
        if p%3!=1 or (2*N*b*c)%p==0 or pow(-d%p,(p-1)//2,p)!=1:continue
        keep,_,_,_=apply(a,b,d,reps,ids,p,False)
        if len(keep)<len(ids):stages.append([p,len(keep)])
        ids=keep
    final={}
    for p in [103]:
        if not ids:break
        if (b*c)%p==0 or pow(-d%p,(p-1)//2,p)!=1:continue
        keep,r,allowed,tags=apply(a,b,d,reps,ids,p,True)
        final=dict(p=p,root=r,allowed=allowed,obtained=tags);ids=keep
    assert not ids,(a,b,ids)
    return dict(a=a,b=b,count=len(reps),good=stages,ramified=final)
if __name__=='__main__':
    for path in sorted(SOURCE.glob('classes-*.json')):print(json.dumps(verify(path),separators=(',',':')),flush=True)
