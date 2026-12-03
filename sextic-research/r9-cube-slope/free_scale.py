"""Forget the third coordinate: all rational cube slopes in one twist at once."""
import argparse,json,math
from pathlib import Path
from sympy import primerange
from mw_sieve import field_masks,orbit,source
from rank2_sieve import residue
ROOT=Path(__file__).parent

def admissible(p,seeds):
    e=(p-1)//math.gcd(p-1,6)
    powers={pow(x,6,p) for x in range(p)}
    full=(1<<len(seeds))-1
    byclass={}
    tbl=[]
    for a in range(p):
        key=pow(a,e,p)
        if key not in byclass:
            if a==0 or (-a)%p in powers:val=full
            else:
                classes={pow((a*h+1)%p,e,p) for h in powers}|{key}
                val=sum(1<<i for i,n in enumerate(seeds) if n%p and pow(n,e,p) in classes)
            byclass[key]=val
        tbl.append(byclass[key])
    return tbl

def rankone(j,seeds,B,pmax):
    full=(1<<len(seeds))-1;seq=[full]*B;used=[]
    for p in primerange(5,pmax+1):
        if j['d']%p==0:continue
        orb=orbit(j['d'],j['points'][0],p,B)
        if not orb:continue
        tbl=admissible(p,seeds);cyc=[tbl[a] for a,b in orb]
        if all(m==full for m in cyc):continue
        seq=[x&y for x,y in zip(seq,cyc*(B//len(orb)))];used.append(p)
        if not any(seq):break
    union=0
    for m in seq:union|=m
    return dict(curve=j['name'],d=j['d'],period=B,primes=used,surviving_mask=hex(union),survive=union.bit_count())

def ranktwo(j,seeds,B,pmax):
    full=(1<<len(seeds))-1;grid=[[full]*B for _ in range(B)];used=[]
    for p in primerange(5,pmax+1):
        if j['d']%p==0:continue
        f=residue(j['d'],*j['points'],p,B)
        if not f:continue
        v=admissible(p,seeds)
        mat=[[v[a] for a,b in row]*(B//len(row)) for row in f]
        if all(all(x==full for x in row) for row in mat):continue
        grid=[[x&y for x,y in zip(row,m)] for row,m in zip(grid,mat*(B//len(mat)))]
        used.append(p)
        if not any(any(row) for row in grid):break
    union=0
    for row in grid:
        for m in row:union|=m
    return dict(curve=j['name'],d=j['d'],period=B,primes=used,surviving_mask=hex(union),survive=union.bit_count())
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--pmax',type=int,default=3000)
    args=ap.parse_args();seeds=[n for n,c in source()]
    js=json.loads((ROOT/'jobs.json').read_text());res=[]
    for j in js:
        if j['tag']!='catalogue' or j['rank']==0:continue
        s=rankone(j,seeds,5040,args.pmax) if j['rank']==1 else ranktwo(j,seeds,420,args.pmax)
        res.append(s);print(s['d'],s['survive'],flush=True)
    (ROOT/'free-scale.json').write_text(json.dumps(res,separators=(',',':'))+'\n')
