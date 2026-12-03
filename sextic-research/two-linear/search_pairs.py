#!/usr/bin/env python3
"""Two nested modular sieves followed by exact sixth roots."""
import argparse
import json
import math
from functools import cache
from pathlib import Path
from sympy import integer_nthroot
from recover import candidates,repeat,MODS

P_FILTERS=[13,19,31,37,43,7,61,73,79,97,109,127,151,163,181,193,211,229,241,271]

@cache
def sixth_mask(p,key):
    powers=[pow(y,6,p) for y in range(p)]
    residues=set(powers)
    return sum(1<<j for j,r in enumerate(powers) if (key-r)%p in residues)

def search(rows,d):
    limit=(1+int(integer_nthroot(max(r[3] for r in rows),6)[0]))*d
    factors=[(p,repeat(p,limit)) for p in P_FILTERS]
    third=second=0
    hits=[]
    for f,n,d,z,t in candidates(rows,d):
        third+=1
        low=int(integer_nthroot((t-1)//2,6)[0])+1
        top=min(z,int(integer_nthroot(t-1,6)[0]))
        if top<low:continue
        # Clip each periodically repeated mask to the interval for y.
        width=top-low+1
        bits=(1<<width)-1
        for p,rep in factors:
            bits &= (sixth_mask(p,t%p)*rep)>>low
            if not bits:break
        while bits:
            bottom=bits&-bits
            y=low+bottom.bit_length()-1
            bits^=bottom
            second+=1
            x,ok=integer_nthroot(t-y**6,6)
            if ok and 0<x<=y and math.gcd(x,y,z,d)==1:
                assert x**6+y**6+z**6==n*d**6
                hits.append([f,int(x),y,z,d])
    return dict(denominator=d,rows=len(rows),z_candidates=third,y_candidates=second,hits=hits)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('input',type=Path);p.add_argument('--denominators',type=int,nargs='+',default=[1]);p.add_argument('--max-f',type=int,default=5000000)
    a=p.parse_args()
    j=[r for r in json.loads(a.input.read_text())['rows'] if r[0]<=a.max_f]
    print(json.dumps([search(j,d) for d in a.denominators],indent=2))
