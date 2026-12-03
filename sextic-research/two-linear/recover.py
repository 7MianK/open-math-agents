"""Sieve possible largest bases and exactly invert the two remaining sixth powers."""
import argparse
import functools
import json
import math
from pathlib import Path
from sympy import integer_nthroot

MODS=[64,81,49,13,19,31,37,43,61,67,73,79,97,103,109,127,139,151,157,163,181,193,199,
      211,223,229,241,271,277,283,307,313,331,337,349,367,373,379,397,169,361,121,529]

@functools.cache
def tables(m):
    v=[pow(z,6,m) for z in range(m)]
    pairs={(a+b)%m for a in set(v) for b in set(v)}
    return v,pairs

@functools.cache
def mask(m,key):
    v,pairs=tables(m)
    return sum(1<<j for j,x in enumerate(v) if (key-x)%m in pairs)

@functools.cache
def repeat(m,cap):
    return ((1<<(m*((cap+m)//m)))-1)//((1<<m)-1)

def candidates(j,denom):
    upper=int(integer_nthroot(max(n for _,_,_,n in j),6)[0])*denom+denom
    factors=[(m,repeat(m,upper)) for m in MODS]
    for f,a,b,n in j:
        N=n*denom**6
        top=int(integer_nthroot(N,6)[0])
        low=int(integer_nthroot((N-1)//3,6)[0])+1
        zbits=((1<<(top-low+1))-1)<<low
        for m,rep in factors:
            zbits &= mask(m,N%m)*rep
            if not zbits:break
        while zbits:
            bottom=zbits&-zbits
            z=bottom.bit_length()-1
            zbits^=bottom
            t=N-z**6
            if t>0:
                yield f,n,denom,z,t

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('input',type=Path);p.add_argument('--denominator',type=int,default=1);p.add_argument('--max-f',type=int,default=5000000)
    a=p.parse_args()
    j=[row for row in json.loads(a.input.read_text())['rows'] if row[0]<=a.max_f]
    for row in candidates(j,a.denominator):print(*row)
