"""Reduce the 3-cover lifts of the complete curve at good primes."""
from collections import Counter
from functools import lru_cache
from math import isqrt
from pathlib import Path
import json,sys
from sympy import primerange, sqrt_mod
from descent import N,HERE

def cube_symbol(x,y,k,p):
    n=(p*p-1)//3
    a,b=1,0
    while n:
        if n&1:a,b=(a*x+b*y*k)%p,(a*y+b*x)%p
        x,y=(x*x+k*y*y)%p,(2*x*y)%p
        n//=2
    return a,b

@lru_cache(maxsize=None)
def powers(p,k):
    return {pow(i,k,p) for i in range(p)}

def ramified103(a,b,d,beta,n):
    """A unit component of beta must be the corresponding unit component of alpha."""
    p=103
    c=a*a+2*b*b; l=2*n*b*b
    if c%p==0 or l%p or l%(p*p)==0:return True
    h=isqrt(c//d)
    roots=sqrt_mod(-d,p,all_roots=True)
    if not roots:return False
    u,j,t=beta
    if t%p==0:return True
    unit=[(r,(u+j*r)*pow(t,-1,p)%p) for r in roots if (u+j*r)%p]
    if len(unit)!=1:return True
    r,z=unit[0]
    return pow(z,(p-1)//3,p)==pow((2*h*r)%p,(p-1)//3,p)

def sieve(a,b,d,reps,limit=400,n=N):
    c=a*a+2*b*b
    l=2*n*b*b
    h=isqrt(c//d)
    assert h*h*d==c
    survivors=list(range(len(reps)))
    stages=[]
    for p in primerange(5,limit+1):
        if not (l*c*6)%p:continue
        # Cubic characters supported on the norm-one component.
        k=(-d)%p
        split=pow(k,(p-1)//2,p)==1
        if (p%3==1)!=split:continue
        cub=powers(p,3);six=powers(p,6)
        inv=pow(2*b,-1,p)
        locals_v=[v for v in range(p) if (a+v)*inv%p in cub
            and (a-v)*inv%p in cub and (v*v+c)*pow(l,-1,p)%p in six]
        poles=n*pow(2,-1,p)%p in six
        if split:
            r=int(sqrt_mod(k,p));sc=h*r%p
            rad=lambda x:pow(x%p,(p-1)//3,p)
            allowed={rad(v+sc) if (v+sc)%p else rad(l)*pow(rad(v-sc),-1,p)%p for v in locals_v}
            if poles:allowed.add(rad(2*b))
        else:
            allowed={cube_symbol(v,h,k,p)for v in locals_v}
            if poles:allowed.add((1,0))
        if len(allowed)==3:continue
        keep=[]
        for i in survivors:
            g,j,t=reps[i]
            if ((g*g+d*j*j)*t)%p==0:
                keep.append(i);continue
            u=rad((g+j*r)*pow(t,-1,p)) if split else cube_symbol(g,j,k,p)
            if u in allowed:keep.append(i)
        if len(keep)<len(survivors):
            stages.append([p,len(keep)])
        survivors=keep
        if not survivors:break
    before_103=list(survivors)
    survivors=[i for i in survivors if ramified103(a,b,d,reps[i],n)]
    return dict(a=a,b=b,initial=len(reps),stages=stages,before_103=before_103,survivors=survivors)

if __name__=='__main__':
    for p in sorted(HERE.glob('classes-*.json')):
        data=json.loads(p.read_text()); y=sieve(data['a'],data['b'],data['d'],data['alphas'])
        print(json.dumps(y,separators=(',',':')),flush=True)
