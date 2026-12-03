"""Enumerate integral sixth-power differences with a common reduced denominator."""
from argparse import ArgumentParser
from collections import Counter
from functools import cache
from math import gcd, prod
import json
import sys


def iroot(n, k):
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + k - 1) // k)
    while True:
        y = ((k - 1)*x + n // x**(k - 1)) // k
        if y >= x:
            return x
        x = y


@cache
def root_power(p, e):
    q = p**(6*e)
    if p == 2:
        return q, [1, q-1, q//2+1, q//2-1]
    if p == 3:
        return q, sorted({(sgn * (1 + j*(q//3))) % q for sgn in (1,-1) for j in range(3)})
    if p % 3 == 2:
        return q, [1,q-1]
    t = 2
    while pow(t,(p-1)//3,p) == 1:
        t += 1
    z = pow(t,(p-1)//3,p)
    m = p
    while m < q:
        m = min(m*m,q)
        z = (z - (z*z+z+1)*pow(2*z+1,-1,m)) % m
    assert (z*z+z+1) % q == 0
    return q, sorted({(sgn*h) % q for sgn in (1,-1) for h in (1,z,(-1-z)%q)})


def factors_sieve(last):
    sp = list(range(last+1))
    for k in range(2,iroot(last,2)+1):
        if sp[k] == k:
            for n in range(k*k,last+1,k):
                if sp[n] == n:
                    sp[n] = k
    for d in range(1,last+1):
        n = d
        f = []
        while n > 1:
            p = sp[n]
            e = 0
            while n%p == 0:
                n //= p
                e += 1
            f.append((p,e))
        yield d,f


def roots(f):
    m = 1
    rs = [0]
    for p,e in f:
        q,ls = root_power(p,e)
        invm = pow(m,-1,q)
        rs = [a + m*(((b-a)*invm)%q) for a in rs for b in ls]
        m *= q
    return rs


def gauss(q, r, g):
    x,y = q,0
    z,t = (r-1)*g % q,g
    while True:
        n = x*x+y*y
        m = z*z+t*t
        if m<n:
            x,y,z,t = z,t,x,y
            n = m
        dot = x*z+y*t
        k = (2*abs(dot)+n-1)//(2*n)
        if dot<0: k=-k
        if not k:
            break
        z,t = z-k*x,t-k*y
    if x*t-y*z < 0:
        z,t=-z,-t
    return x,y,z,t


def ceildiv(a,b):
    return -((-a)//b)


def triangle(q,r,g,M):
    x,y,z,t=gauss(q,r,g)
    det=q*g
    jl=ceildiv(min(0,x,-y)*M,det)
    jh=max(0,x,-y)*M//det
    if jl==jh==0 and (x*y<=0):
        return
    for j in range(jl,jh+1):
        il,ih=-2*M,2*M
        # The reduced coefficient i cannot exceed 2M because the reduced
        # basis has angle between 60 and 120 degrees and |(u,v)| <= M.
        for a,b in ((x,1-z*j),(y,1-t*j),(-x-y,-M+(z+t)*j)):
            if a>0: il=max(il,ceildiv(b,a))
            elif a<0: ih=min(ih,b//a)
            elif b>0:
                ih=il-1
                break
        for i in range(il,ih+1):
            u,v=x*i+z*j,y*i+t*j
            yield u+v,v


def run(H,first,last,path,divisible=1,full=False):
    lim=4*H**6
    stats=Counter()
    moduli=[13,19,37,43,49,64,81,127]
    allowed=[]
    for m in moduli:
        powers={pow(a,6,m) for a in range(m)}
        pairs={(a+b)%m for a in powers for b in powers}
        allowed.append((m,{(a+b)%m for a in pairs for b in pairs}))
    out=open(path,'w')
    for d,f in factors_sieve(last):
        if d<first or d%divisible:continue
        q=d**6
        M=1+iroot(lim*q//6,5)
        if len(f)==1:
            p=f[0][0]
            upper=2*M*p if p in (2,3) else 3*M*M
            if q>upper:
                stats['prime_power_bound']+=1
                continue
        g=1 if full else prod(p for p in (2,3,7) if d%p)
        for r in roots(f):
            stats['root_lattices']+=1
            for U,V in triangle(q,r,g,M):
                if gcd(V,d)!=1 or gcd(U,g)!=1:continue
                diff=U**6-V**6
                if diff>lim*q:continue
                n,t=divmod(diff,q)
                assert t==0
                stats['differences']+=1
                nn=n
                hh=H
                if full:
                    for p,k in ((2,8),(3,9),(7,7)):
                        while nn%k==0 and nn%(p**6)==0:
                            nn//=p**6
                            hh//=p
                if not 4<=nn<=4*hh**6:continue
                if not all(nn%k in (1,2,3,4) for k in (7,8,9)):continue
                if not all(nn%m in elt for m,elt in allowed):continue
                stats['passed']+=1
                stats['largest_U']=max(stats['largest_U'],U)
                print(n,U,V,d,file=out)
    out.close()
    print(json.dumps(dict(H=H,first=first,last=last,divisible=divisible,full=full,**stats)),flush=True)


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('H',type=int)
    p.add_argument('first',type=int)
    p.add_argument('last',type=int)
    p.add_argument('points')
    p.add_argument('--divisible',type=int,default=1)
    p.add_argument('--full',action='store_true')
    run(**{('path' if k=='points' else k):v for k,v in vars(p.parse_args()).items()})
