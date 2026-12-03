"""Exact Chinese-remainder construction of a locally soluble multiplier class."""
from math import gcd,lcm
import json

ROWS=[(2,8,4,1),(3,108,3,1),(7,10,2,2),(31,32,1,10),
      (67,40,1,51),(79,84,1,20),(139,156,1,34),(223,54,1,152)]


def split(n,p):
    e=0
    while n%p==0:
        n//=p
        e+=1
    return e,n


def progression(depth=0):
    M=lcm(*(m for _,m,_,_ in ROWS))
    r,D=0,1
    table=[]
    for p,m,a,zunit in ROWS:
        k={2:3,3:2}.get(p,1)
        # Exact target valuation of L, optionally increased by 6*depth.
        target=(12 if p in (2,3) else 6)+6*depth
        v36,u36=split(36,p)
        c,unit=split(M//m,p)
        b=a+c
        h=target-v36-b
        if h<0 or target-v36<split(31104,p)[0]+k:
            raise ValueError('target too small for the linear term')
        weight=(-u36*unit*zunit)%(p**k)
        u=pow(weight,-1,p**k)
        mod=p**(h+k);residue=u*p**h
        # Intersect r (mod D) with the new condition.
        r+=D*((residue-r)*pow(D,-1,mod)%mod)
        D*=mod
        table.append(dict(p=p,m=m,a=a,zunit=zunit,k=k,b=b,h=h,weight=weight,
                          runit=u,rmod=residue,modulus=mod,target=target))
    for row in table:
        if r%row['modulus'] != row['rmod']:
            raise ValueError('CRT result does not match the table')
    return dict(M=M,r=r,D=D,n0=1+M*r,step=M*D,table=table)


if __name__=='__main__':
    print(json.dumps(progression(),indent=2))
