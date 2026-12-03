"""Projective fibers with one reduced rational coordinate, the other two unrestricted."""
import argparse
import functools
import json
import math
import sys
from pathlib import Path
from sympy import factorint,integer_nthroot,primerange

ROOT=Path(__file__).parent.resolve()
sys.path.insert(0,str(ROOT.parent/'linear-seeds'))
from search import SMALL,local,integer_representations
ANISO=(2,3,7,31,67,79,139,223)

def sweep(n,Q):
    cubes=[];bad=[]
    counts=[0,0,0,0]
    for q in range(1,Q+1):
        if any(q%p==0 for p in ANISO):continue
        bound=integer_nthroot(n*q**6-1,6)[0]
        const=n*q**6
        for h in range(1,bound+1):
            if math.gcd(h,q)>1:continue
            counts[0]+=1
            r=const-h**6
            if not all(local(r,p) for p in (2,3,7)):continue
            counts[1]+=1
            if not all(local(r,p) for p in SMALL):continue
            counts[2]+=1
            fac={int(p):int(v) for p,v in factorint(r).items()}
            exclude=next((p for p in fac if p>400 and not local(r,p)),None)
            if exclude:
                bad.append([h,q,exclude,fac[exclude]])
                continue
            counts[3]+=1
            cubes.append(dict(h=h,q=q,residual=r,factors=fac,
                              integer_pairs=integer_representations(r,fac)))
    return dict(n=n,max_denominator=Q,counts=counts,locally_soluble=cubes,bad_primes=bad)

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--denom',type=int,default=13);a.add_argument('--n',type=int,default=131944506981915861938433)
    args=a.parse_args()
    print(json.dumps(sweep(args.n,args.denom),separators=(',',':')))
