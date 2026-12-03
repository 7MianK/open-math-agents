"""Two-generator finite reduction check on the unique rank-two catalogue twist."""
import argparse
import json
import math
from pathlib import Path
from sympy import primerange
from mw_sieve import add,on_field,field_masks,source,orbit
ROOT=Path(__file__).parent

def all_multiples(R,p,k):
    c=[None]
    while len(c)<k:c.append(add(c[-1],R,p))
    return c

def residue(d,P,Q,p,B):
    sizes=[len(orbit(d,r,p,B)) for r in (P,Q)]
    if not all(sizes): return None
    pts=[all_multiples(on_field(r,p),p,k) for r,k in zip((P,Q),sizes)]
    def cds(z):
        if z is None:return (2,0)
        u,v=z;return ((pow(36*d+v,6,p)+pow(36*d-v,6,p))%p,pow(6*u,6,p))
    return [[cds(add(a,b,p)) for b in pts[1]] for a in pts[0]]

def do(j,seeds,B,pmax):
    P,Q=j['points'];d=j['d'];ss=j['scales'];full=(1<<len(seeds))-1
    fields=[]
    for p in primerange(5,pmax+1):
        if d%p==0:continue
        f=residue(d,P,Q,p,B)
        if f:fields.append((p,f,field_masks(p,seeds)))
    out=[]
    for i,jj in ss:
        grid=[[full]*B for _ in range(B)];used=[]
        for p,f,v in fields:
            if i*jj%p==0:continue
            used.append(p)
            k,l=pow(i,6,p),pow(jj,6,p)
            masks=[[v[(k*a+l*b)%p] for a,b in r]*(B//len(r)) for r in f]
            grid=[[x&y for x,y in zip(row,m)] for row,m in zip(grid,masks*(B//len(masks)))]
            if not any(any(row) for row in grid):break
        union=0
        for row in grid:
            for mask in row:union|=mask
        out.append(dict(scale=[i,jj],primes=used,surviving_mask=hex(union),survive=union.bit_count()))
    return dict(d=d,B=B,pmax=pmax,scales=out)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--period',type=int,default=60);a.add_argument('--pmax',type=int,default=1500)
    args=a.parse_args();j=next(k for k in json.loads((ROOT/'jobs.json').read_text()) if k['name']=='9747f2')
    r=do(j,[n for n,c in source()],args.period,args.pmax)
    out=ROOT/f'rank2-{args.period}.json';out.write_text(json.dumps(r,separators=(',',':'))+'\n')
    print(len(r['scales']),sum(k['survive'] for k in r['scales']),max(len(t['primes']) for t in r['scales']))
