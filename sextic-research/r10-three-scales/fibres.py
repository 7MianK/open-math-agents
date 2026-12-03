"""Cubic-gap fibres of two independently scaled pairs and a free singleton."""
from collections import Counter
from functools import cache
from itertools import product
from pathlib import Path
from math import gcd, isqrt
import sys, json

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / 'r9-linked-sums'))
from linked import identities

@cache
def inputs():
    source = identities()+[((1,132,133),(71,92,147))]
    fibres = []
    for index, pair in enumerate(source,1):
        for side in (0,1):
            left, right = pair[side], pair[1-side]
            for i,e in enumerate(left):
                cc = tuple(n for j,n in enumerate(left) if j != i)
                c = sum(n**6 for n in cc)
                for j,f in enumerate(right):
                    dd = tuple(n for k,n in enumerate(right) if k != j)
                    d = sum(n**6 for n in dd)
                    assert c - d == f**6 - e**6
                    for sign in (1,-1):
                        t = f**3-sign*e**3
                        fibres.append((index,side,e,f,sign,cc,dd,c,d,t))
    return fibres

def primes(n):
    return [i for i in range(2,n+1) if all(i%a for a in range(2,isqrt(i)+1))]

@cache
def powers(modulus,deg):
    return {pow(i,deg,modulus) for i in range(modulus)}

@cache
def finite(zgap,q):
    cubes=powers(q,3)
    return {(zgap*(2*h+zgap))%q for h in cubes if (h+zgap)%q in cubes}

def obstruct(c,d,t,q):
    if gcd(6*d*t,q)>1: return False
    # At poles s^6 has leading unit (2T/D) times a cube, at any denominator.
    if (2*t*pow(d,-1,q))%q in powers(q,3): return False
    lhs=finite(t%q,q)
    return all((c+d*h)%q not in lhs for h in powers(q,6))

def run():
    args=inputs()
    assert len({r[-3:] for r in args})==19692
    used=Counter()
    remain=[]
    certs=[]
    for idx,side,e,f,sign,cc,dd,c,d,t in args:
        for q in good:
            if obstruct(c,d,t,q):
                used[q]+=1
                certs.append((idx,side,e,f,sign,q))
                break
        else: remain.append((idx,side,e,f,sign,cc,dd,c,d,t))
    print('inputs',len(args),'blocked',len(certs),'remaining',len(remain),sorted(used.items()),flush=True)
    (ROOT/'obstructions.json').write_text(json.dumps(certs,separators=(',',':'))+'\n')
    (ROOT/'open.json').write_text(json.dumps(remain,separators=(',',':'))+'\n')
if __name__=='__main__':
    good=[p for p in primes(2000) if p%3==1]
    run()
