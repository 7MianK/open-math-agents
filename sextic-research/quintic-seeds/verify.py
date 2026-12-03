#!/usr/bin/env python3
"""Check the public seeds and positive local/formal branches for simultaneous stages."""
import csv
import json
import math
import re
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

ROOT=Path(__file__).parent

def public_examples():
    answer=[]
    with (ROOT/'catalogue-zeroes.csv').open(newline='') as stream:
        for row in csv.DictReader(stream):
            form,_=row['Identity'].split(' = ')
            tokens=re.findall(r'([+-]?)(\d+)\^5',form.replace(' ',''))
            pairs=[(int(n),-1 if s=='-' else 1) for s,n in tokens]
            assert len(pairs)==5 and sum(s*n**5 for n,s in pairs)==0
            pos=[n for n,s in pairs if s==1];neg=[n for n,s in pairs if s==-1]
            if len(neg)==1:pos,neg=neg,pos
            if len(pos)!=1:continue
            f,=pos
            assert math.gcd(f,*neg)==1 and f**5==sum(n**5 for n in neg)
            k=f**6-sum(n**6 for n in neg)
            low,high=0,f
            while high-low>1:
                m=(low+high)//2
                if m**6<=k:low=m
                else:high=m
            assert low**6<k<high**6
            answer.append(dict(f=f,bases=sorted(neg),fifth_equality=True,missing_residual=k,lower_sixth_root=low))
    assert [x['f'] for x in answer]==[144,85359]
    return answer

def equations(p,e,h,x,y,z):
    c=int(p in (2,3))
    f=1+p**5*h
    q=(f**5-1)//p**5-(x**5+y**5+z**5)
    r=(f**6-1)//p**(5+c)-p**(1-c)*(x**6+y**6+z**6)-e**6//p**(5+c)
    assert e**6%p**(5+c)==0
    return q,r

def hensel_control(p,e,n):
    assert (e%4 if p==2 else e%p)==0
    x,y=1,1
    z={2:1,3:1 if e%9==0 else 2,7:3}[p]
    h=(x**5+y**5+z**5)*pow(5,-1,p)%p
    assert all(v%p==0 for v in equations(p,e,h,x,y,z))
    m=p
    for _ in range(1,n):
        lifts=[]
        for dh,dx in product(range(p),repeat=2):
            hh,xx=h+m*dh,x+m*dx
            if all(v%(m*p)==0 for v in equations(p,e,hh,xx,y,z)):
                lifts.append((hh,xx))
        assert len(lifts)==1
        h,x=lifts[0];m*=p
    f=1+p**5*h
    assert (f**5-1-sum((p*v)**5 for v in [x,y,z]))%(m*p**5)==0
    assert (f**6-1-sum((p*v)**6 for v in [x,y,z])-e**6)%(m*p**(5+int(p in (2,3))))==0
    return dict(prime=p,missing_base=e,lift_exponent=n,modulus=m,h=h,x=x,y=y,z=z)

def mul(a,b,N):
    out=[Q(0)]*(N+1)
    for i,u in enumerate(a):
        if u:
            for j in range(min(len(b),N+1-i)):
                out[i+j]+=u*b[j]
    return out

def binomial(a,exponent,N):
    assert a[0]==1
    t=a.copy();t[0]=Q(0)
    one=[Q(1)]+[Q(0)]*N
    out=one.copy()
    power=one
    coef=Q(1)
    for j in range(1,N+1):
        coef*=Q(exponent-j+1,j)
        power=mul(power,t,N)
        if not any(power):break
        out=[x+coef*y for x,y in zip(out,power)]
    return out

def series_control(shape,N):
    S=sum(x**5 for x in shape);V=sum(x**6 for x in shape);u=Q(5,6*S)
    a=[Q(1)]+[Q(0)]*(N+5);a[5]=S/u**5
    normalized_f=binomial(a,Q(1,5),N+5)
    assert binomial(normalized_f,5,N+5)==a
    k=[z*u**6 for z in binomial(normalized_f,6,N+5)]
    k[0]-=u**6;k[6]-=V
    assert all(x==0 for x in k[:5])
    target=k[5:];assert target[0]==1
    normalized_e=binomial(target,Q(1,6),N)
    assert binomial(normalized_e,6,N)==target
    return dict(shape=shape,distinguished_input=str(u),order_in_w=N)

if __name__=='__main__':
    print(json.dumps(dict(public_seeds=public_examples(),
                         local_controls=[hensel_control(p,e,30) for p in (2,3,7) for e in (84,168,756)],
                         formal_controls=[series_control(a,18) for a in [(1,1,1),(1,2,3),(3,7,11)]]),
                     indent=2))
