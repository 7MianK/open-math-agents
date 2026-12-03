"""Screen multiples of rational points for square x and cube y on y²=x³±K."""
import argparse
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import subprocess
import numpy as np

def add(P,Q,p):
    if P is None: return Q
    if Q is None: return P
    x,y=P;u,v=Q
    if x==u:
        if (y+v)%p==0: return None
        slope=3*x*x*pow(2*y,-1,p)%p
    else: slope=(y-v)*pow((x-u)%p,-1,p)%p
    t=(slope*slope-x-u)%p
    return (t,(slope*(x-t)-y)%p)

def cycle(P,p):
    points=[None]
    while True:
        Q=add(points[-1],P,p)
        if Q is None:return points
        points.append(Q)
        assert len(points)<=2*p+2

def primes(n):
    return [p for p in range(5,n) if all(p%i for i in range(2,int(p**0.5)+1))]
PRIMES=primes(400)
def sieve(C,P,S,linear,mixed):
    assert P[1]**2==P[0]**3+C
    if S: assert S[1]**2==S[0]**3+C
    if S:
        # Negating both coefficients gives the same square/cube test.
        ns=np.repeat(np.arange(-mixed,mixed+1),mixed)
        ms=np.tile(np.arange(1,mixed+1),2*mixed+1)
        mask=ns!=0;ns,ms=ns[mask],ms[mask]
    else:ns=np.arange(1,linear+1);ms=None
    initial=len(ns)
    for p in PRIMES:
        if C%p==0:continue
        denoms=[v.denominator for T in (P,S) if T for v in T]
        if any(d%p==0 for d in denoms):continue
        def reduce(T):return tuple(v.numerator*pow(v.denominator,-1,p)%p for v in T)
        squares={i*i%p for i in range(p)}
        cubes={i**3%p for i in range(p)}
        def eligible(pt): return pt is None or pt[0] in squares and pt[1] in cubes
        pts=cycle(reduce(P),p)
        if S is None:
            ok=np.array([eligible(pt) for pt in pts])[ns%len(pts)]
        else:
            qs=cycle(reduce(S),p)
            # Once only a few candidates remain, avoid constructing the full table.
            ok=np.fromiter((eligible(add(pts[int(i)],qs[int(j)],p)) for i,j in zip(ns%len(pts),ms%len(qs))),bool,count=len(ns))
            ms=ms[ok]
        ns=ns[ok]
        if not len(ns):break
    result=ns.tolist() if S is None else list(zip(ns.tolist(),ms.tolist()))
    return initial,result

def points(gp,C):
    expr=f'e=ellinit([0,{C}]); b=ellrank(e); for(i=1,#b[4],print(b[4][i][1]," ",b[4][i][2]))\n'
    r=subprocess.run([gp,'-fq','-s','128M'],text=True,input=expr,capture_output=True,timeout=6)
    if r.returncode or r.stderr.strip():raise RuntimeError(r.stderr[:200])
    return sorted(set(tuple(Fraction(x) for x in s.split()) for s in r.stdout.splitlines()))

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--gp',default='gp');ap.add_argument('--census',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True);ap.add_argument('--linear',type=int,default=200000)
    ap.add_argument('--mixed',type=int,default=40);args=ap.parse_args()
    # Planted genuine square/cube test on y²=x³+63.
    assert 1 in sieve(63,(Fraction(1),Fraction(8)),None,10,3)[1]
    rows=[json.loads(l) for l in args.census.read_text().splitlines()]
    with args.out.open('w') as out:
        for row in rows:
            if row['excluded']:continue
            for C in (row['K'],-row['K']):
                try: seeds=points(args.gp,C)
                except subprocess.TimeoutExpired: continue
                for P,S in [(P,None) for P in seeds]+list(combinations(seeds,2)):
                    tested,alive=sieve(C,P,S,args.linear,args.mixed)
                    rec={'K':row['K'],'C':C,'seeds':[[str(v) for v in T] for T in (P,S) if T],
                         'tested':tested,'survivors':alive}
                    print(json.dumps(rec),file=out,flush=True)
if __name__=='__main__':main()
