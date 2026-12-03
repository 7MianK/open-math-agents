"""Certify Q_p points of the genus-46 fibre at all exceptional and small primes."""
from fractions import Fraction as F
from functools import lru_cache
import json, math,sys
from pathlib import Path
from sympy import factorint,isprime,primerange,sqrt_mod
from coupled import data
from masks import root_count
HERE=Path(__file__).resolve().parent
N,ram,_=data()[0]
@lru_cache(maxsize=None)
def valuation(a,p):
    v=0
    while not a%p:
        a//=p
        v+=1
    return v,a
def power_test(num,den,p,k):
    if num==0:return True
    a,x=valuation(num,p);b,y=valuation(den,p)
    if (a-b)%k:return False
    if p==2:mod=8 if k%2==0 else 2
    elif p==3 and k%3==0:mod=9
    else:mod=p
    v=x*pow(y,-1,mod)%mod
    if p==2:return v==1
    if p==3:return v in ((1,8) if k==3 else (1,))
    return root_count(v,p,k)>0

def verify(a,b,p,row):
    if row[0]=='section':return power_test(N,2,p,6)
    if row[0]=='at-w-zero':
        d,u=row[1:]
        h=F(a*d**3,b)
        if p<=3 or h.denominator%p==0:return False
        h0=h.numerator*pow(h.denominator,-1,p)%p
        v=(h0-u)%p
        disc=-h*h-2*d**6
        return (u and v and (u*u+v*v+d**6)%p==0 and power_test(disc.numerator,disc.denominator,p,2)
                and root_count(u,p,3) and root_count(v,p,3))
    if row[0]=='simple':
        u=row[1];t=a*pow(b,-1,p)%p;v=(t-u)%p
        return (p>3 and N%p==0 and b%p and u and v and u!=v and
                (u*u+v*v+1)%p==0 and root_count(u,p,3) and root_count(v,p,3))
    r,d=row[1:]
    ynum=a*d**3-b*r**3
    yden=b*d**3
    wnum=(b*r**3)**2+(b*d**3)**2+ynum**2
    return power_test(ynum,yden,p,3) and power_test(wnum,N*yden*yden,p,6)

def certify(a,b,p):
    if verify(a,b,p,['section']):return ['section']
    if p>3 and not N%p and b%p:
        t=a*pow(b,-1,p)%p
        v=sqrt_mod(-t*t-2,p)
        if v is not None:
            row=['simple',(t+int(v))*pow(2,-1,p)%p]
            if verify(a,b,p,row):return row
    qb=valuation(b,p)[0]
    if p>3 and qb%3==0:
        d=p**(qb//3)
        h=F(a*d**3,b);h0=h.numerator*pow(h.denominator,-1,p)%p
        disc=(-h0*h0-2*d**6)%p
        if not disc or pow(disc,(p-1)//2,p)==1:
            v=int(sqrt_mod(disc,p))
            row=['at-w-zero',d,(h0+v)*pow(2,-1,p)%p]
            if verify(a,b,p,row):return row
    ds=[p**(qb//3),1]
    if p<=7:ds+=list(p**j for j in range(1,min(12,qb//3+6)))
    radius=min(p,800) if p>7 else 1300
    for d in dict.fromkeys(ds):
        for r in range(radius):
            if d>1 and not r%p:continue
            cand=['x',r,d]
            if verify(a,b,p,cand):return cand
    return None

def exceptional(a,b):
    return sorted(set(primerange(2,8465))|set(ram)|set(factorint(a*b*(a*a+b*b)*(a*a+2*b*b))))

def run(a,b):
    order=exceptional(a,b)
    cert={}
    for p in [2,3,7,*ram]+order:
        if p in cert:continue
        w=certify(a,b,p)
        if w is None:return None,p
        cert[p]=w
    assert len(cert)==len(order) and all(verify(a,b,p,cert[p]) for p in order)
    return dict(N=N,a=a,b=b,primes=[[p,*cert[p]] for p in order]),None

if __name__=='__main__':
    source=HERE/'first-1m.jsonl'
    rows=sorted((max(a,b),a,b) for a,b,reason in map(json.loads,source.read_text().splitlines()) if reason is None)
    found=0
    for h,a,b in rows:
        cert,p=run(a,b)
        print(h,a,b,f'failed to certify at {p}' if p else f'certified at {len(cert["primes"])} primes and all others by Weil',flush=True)
        if cert:
            (HERE/f'everywhere-{a}-{b}.json').write_text(json.dumps(cert)+'\n')
            found+=1
            if found==len(rows):break
