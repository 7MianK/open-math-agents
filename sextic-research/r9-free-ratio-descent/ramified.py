"""Evaluate the complete unit and valuation cube classes at split coefficient primes."""
from functools import lru_cache
from pathlib import Path
import json
from sympy import factorint,sqrt_mod
from math import isqrt
from descent_ratio import SEEDS,ROOT,val

@lru_cache(maxsize=None)
def root(d,p):
    z=sqrt_mod(-d,p)
    return int(z) if z is not None else None

def components(d,p,z,g,j,t):
    # The norm of g+j sqrt(-d) bounds each component valuation.
    h=val(g*g+d*j*j,p)[0]
    m=p;r=z
    for _ in range(h):
        r+=m*((-((r*r+d)//m)*pow(2*r,-1,p))%p);m*=p
    vt,ut=val(t,p)
    out=[]
    for x in ((g+j*r)%m,(g-j*r)%m):
        assert x
        v,u=val(x,p)
        out.append(((v-vt)%3,u*pow(ut,-1,p)%p))
    return out

def ramified(row,alive):
    c,n,d=row['H'],row['N'],row['D'];h=isqrt(c//d)
    primes=SEEDS.get(n) or list(factorint(n));stages=[]
    for p in primes:
        if p<=3 or c%p==0 or p%3!=1:continue
        en,un=val(n,p)
        if en%6==0:continue
        z=root(d,p)
        if z is None:return [],[[p,0]]
        # v must be a unit cube, and v=±h*z mod p.
        chi=lambda t:pow(t%p,(p-1)//3,p)
        if chi(h*z)!=1:return [],[[p,0]]
        # One component is a unit congruent to ±2h z, the other follows by norm.
        unit=(0,chi(2*h*z))
        other=(en%3,chi(un)*pow(unit[1],-1,p)%p)
        expected=sorted([unit,other])
        keep=[]
        for i in alive:
            ab=components(d,p,z,*row['reps'][i])
            observed=sorted((e,chi(u)) for e,u in ab)
            if observed==expected:keep.append(i)
        if len(keep)<len(alive):stages.append([p,len(keep)])
        alive=keep
        if not alive:break
    return alive,stages

if __name__=='__main__':
    for path in sorted(ROOT.glob('case-*.json')):
        r=json.loads(path.read_text());a,ss=ramified(r,r['survivors'])
        print(json.dumps(dict(F=r['F'],U=r['U'],V=r['V'],stages=ss,survivors=a),separators=(',',':')))
