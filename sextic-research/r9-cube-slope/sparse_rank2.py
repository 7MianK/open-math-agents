"""Refine surviving rank-two residue pairs when the period is enlarged."""
import argparse,json,math
from pathlib import Path
from sympy import primerange
from run import source
from mw_sieve import orbit,add,on_field,field_masks
from rank2_sieve import all_multiples
ROOT=Path(__file__).parent

def group(j,p,B):
    d=j['d'];P,Q=j['points']
    if d%p==0:return None
    lens=[len(orbit(d,X,p,B)) for X in (P,Q)]
    if not all(lens):return None
    M=[all_multiples(on_field(R,p),p,o) for R,o in zip((P,Q),lens)]
    return (p,*M)

def check(j,seeds,periods,pmax):
    d=j['d'];B=periods[-1]
    fields=[group(j,p,B) for p in primerange(5,pmax+1)]
    fields=[(p,P,Q,field_masks(p,seeds),{}) for t in fields if t for p,P,Q in (t,)]
    out=[]
    for i,jj in j['scales']:
        grid={(0,0):(1<<len(seeds))-1};old=1;used=set();counts=[]
        for N in periods:
            assert N%old==0
            grid={(a,b):z for (c,e),z in grid.items() for a in range(c,N,old) for b in range(e,N,old)};old=N
            for p,P,Q,v,cache in fields:
                r,s=len(P),len(Q)
                if p in used or N%r or N%s or i*jj%p==0:continue
                used.add(p)
                u,w=pow(i,6,p),pow(jj,6,p);t={};m={}
                for (a,b),z in grid.items():
                    h=(a%r,b%s)
                    if h not in m:
                        if h not in cache:
                            R=add(P[h[0]],Q[h[1]],p)
                            if R is None:cache[h]=(2,0)
                            else:
                                x,y=R
                                cache[h]=((pow(36*d+y,6,p)+pow(36*d-y,6,p))%p,pow(6*x,6,p))
                        f,g=cache[h];m[h]=v[(u*f+w*g)%p]
                    zz=z&m[h]
                    if zz:t[(a,b)]=zz
                grid=t
                if not grid:break
            counts.append(len(grid))
            if not grid:break
        total=0
        for m in grid.values():total|=m
        out.append(dict(scale=[i,jj],primes=sorted(used),surviving_mask=hex(total),survive=total.bit_count(),cells=counts))
    return dict(periods=periods,pmax=pmax,rows=out)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--periods',default='60,180,1260,5040');ap.add_argument('--pmax',type=int,default=1500)
    args=ap.parse_args();P=list(map(int,args.periods.split(',')))
    j=next(k for k in json.loads((ROOT/'jobs.json').read_text()) if k['name']=='9747f2')
    r=check(j,[n for n,c in source()],P,args.pmax);(ROOT/'rank2-sparse.json').write_text(json.dumps(r,separators=(',',':'))+'\n')
    print(sum(x['survive'] for x in r['rows']),len(r['rows']),max(len(x['primes']) for x in r['rows']))
