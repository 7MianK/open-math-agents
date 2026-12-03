"""Exact primitive congruence tests on the two original equations, retaining necessary conditions."""
import argparse
from collections import Counter
from functools import lru_cache
from fractions import Fraction
import json
import math
from pathlib import Path
from sympy import primerange, sqrt_mod
from masks import data, root_count

HERE=Path(__file__).resolve().parent

@lru_cache(maxsize=None)
def powers(p,m):
    cubes={pow(x,3,m) for x in range(m)}
    sixths={x*x%m for x in cubes}
    units={x for x in sixths if x%p}
    reps={}
    for x in range(m):
        if x not in reps:
            for u in units:
                reps[x*u%m]=x
    return cubes,sixths,reps

@lru_cache(maxsize=None)
def mask(p,m,n):
    cubes,sixths,_=powers(p,m)
    rhs={n*w%m for w in sixths}
    finite={(x+y)%m for x in cubes for y in cubes if (x*x+y*y+1)%m in rhs}
    inverse=set()
    # Z not a unit. By symmetry take X=1; the normalized N has valuation below 6.
    for z in cubes:
        if z%p:continue
        for y in cubes:
            if (1+y*y+z*z)%m not in rhs:continue
            s=(1+y)%m
            # equation s=t*z for finite slopes, z=t*s for the inverse chart.
            if s==z==0:return set(range(m)),set(range(0,m,p))
            g=math.gcd(z,m)
            if not s%g:
                modulus=m//g
                finite.update(range(s//g*pow(z//g,-1,modulus)%modulus,m,modulus))
            g=math.gcd(s,m)
            if not z%g:
                modulus=m//g
                k=z//g*pow(s//g,-1,modulus)%modulus
                inverse.update(t for t in range(k,m,modulus) if not t%p)
    return finite,inverse

def good(n,a,b,p,m):
    while not n%p**6:n//=p**6
    _,_,reps=powers(p,m)
    fin,inf=mask(p,m,reps[n%m])
    if b%p:return a*pow(b,-1,m)%m in fin
    return b*pow(a,-1,m)%m in inf

def ramified(a,b,p):
    if b%p==0:return root_count(-1,p,6)>0
    t=a*pow(b,-1,p)%p
    disc=(-t*t-2)%p
    if disc and pow(disc,(p-1)//2,p)!=1:return False
    if p%3==2:return True
    v=int(sqrt_mod(disc,p))
    return all(u==0 or pow(u,(p-1)//3,p)==1 for u in ((t+v)*pow(2,-1,p)%p,(t-v)*pow(2,-1,p)%p))

def run(H):
    rows=data()
    start=HERE.parent/'r9-slope-obstruction'/f'local-{H}.jsonl'
    live=[tuple(json.loads(row)) for row in start.read_text().splitlines()]
    stats=[]
    def filter_step(key,fn):
        nonlocal live
        live=[row for row in live if fn(*row)]
        stats.append([key,len(live)])
    filter_step('positive',lambda i,a,b: a)
    for p,m in [(2,64),(3,81),(7,49),(13,13),(19,19),(31,31),(37,37),(43,43),(61,61),(73,73),(97,97),(109,109),(127,127),(163,163)]:
        filter_step(m,lambda i,a,b:good(rows[i][0],a,b,p,m))
    filter_step('ramified',lambda i,a,b:all(ramified(a,b,p) for p,e in zip(*rows[i][1:]) if p>3 and e%6))
    for p in primerange(5,301):
        filter_step(p,lambda i,a,b:good(rows[i][0],a,b,p,p))
        if not live:break
    def control(n,x,y,z):
        s=Fraction(x**3+y**3,z**3)
        for p,m in [(2,64),(3,81),(7,49)]+[(p,p) for p in primerange(5,101)]:
            assert good(n,s.numerator,s.denominator,p,m),(n,s,p)
    for x,y,z in [(1,2,3),(9,21,5),(7,63,14),(5,9,1),(64,27,49)]:
        control(x**6+y**6+z**6,x,y,z)
    print(json.dumps(dict(height=H,initial=len(start.read_text().splitlines()),stages=stats,remaining=live,controls=5),indent=2))
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('height',type=int)
    run(parser.parse_args().height)
