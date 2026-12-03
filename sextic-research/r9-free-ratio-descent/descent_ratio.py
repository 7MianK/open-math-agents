"""Enumerate cube classes of v+sqrt(-H) with norm N times a sixth power.
The class-enumeration code is adapted from ../r9-survivor-genus2/elements.py.
"""
from fractions import Fraction
from itertools import product
from math import gcd, prod,isqrt
from pathlib import Path
from sympy import factorint,primerange,sqrt_mod
import json,sys
ROOT=Path(__file__).parent
sys.path.insert(0,str(ROOT.parent/'r9-survivor-genus2'))
from descent import val,gp
from sieve import powers,cube_symbol

def generators(c,l,seed_primes):
    fc=factorint(c)
    d=prod(int(p)for p,e in fc.items()if e%2)
    assert d not in (1,3), "cubic unit enumeration assumes the units are ±1"
    pri=sorted({2,*seed_primes,*map(int,fc)})
    setup=f'K=bnfinit(x^2+{d});P={pri};F=vector(#P,i,idealprimedec(K,P[i]));'
    meta=gp(setup+'print(K.cyc);for(i=1,#P,print([P[i],F[i][1].e,F[i][1].f,Vec(bnfisprincipal(K,F[i][1],0))]));')
    cyc,parts=meta[0],meta[1:]
    opts=[]
    for p,e,f,g in parts:
        nu,ell=val(l,p);delta=val(c,p)[0]
        if e==2:oo={(nu%3,)}
        elif f==2:
            if nu%2:return d,[]
            oo={((nu//2)%3,)}
        else:
            k=(p==2)+delta//2
            oo={(k%3,(nu-k)%3),((nu-k)%3,k%3)}
            if nu%2==0 and (p==2 or (nu-2*k)%6==0 or pow(ell%p,(p-1)//2,p)==1):
                oo.add(((nu//2)%3,)*2)
        opts.append(sorted(oo))
    out=[]
    for vv in product(*opts):
        cls=[0]*len(cyc)
        for (p,e,f,g),h in zip(parts,vv):
            z=h[0]-(h[1] if len(h)==2 else 0)
            cls=[(ii+z*jj)%mm for ii,jj,mm in zip(cls,g,cyc)]
        jr=[]
        for r,m in zip(cls,cyc):
            k=gcd(3,m)
            if r%k:break
            m0=m//k
            j0=(-r//k)*pow(3//k,-1,m0)%m0 if m0>1 else 0
            jr.append([j0+i*m0 for i in range(k)])
        else:
            for jj in product(*jr):out.append((vv,list(jj)))
    if not out:
        assert gp(f'K=bnfinit(x^2+{d});print(bnfcertify(K));')==[1]
        return d,[]
    code=[setup,'print(bnfcertify(K));', 'U=idealhnf(K,1);']
    for vv,jj in out:
        code.append(f'v={list(map(list,vv))}; jj={jj}; ii=U; for(i=1,#P,for(k=1,#v[i],if(v[i][k],ii=idealmul(K,ii,idealpow(K,F[i][k],v[i][k])))));j=U;for(i=1,#jj,j=idealmul(K,j,idealpow(K,K.gen[i],jj[i],1),1));aa=bnfisprincipal(K,idealmul(K,ii,idealpow(K,j,3)),3);if(aa[1]!=0*aa[1],error("not principal")); z=lift(nfbasistoalg(K,aa[2]));t=denominator(z);print([t*polcoef(z,0),t*polcoef(z,1),t]);')
    vals=gp('\n'.join(code))
    assert vals[0]==1 and len(vals)==len(out)+1
    return d,vals[1:]
def sieve(c,n,d,reps,limit=500):
    h=isqrt(c//d);assert d*h*h==c
    alive=list(range(len(reps)));stages=[]
    for p in primerange(5,limit+1):
        if not alive:break
        if n*c%p==0:continue
        k=(-d)%p;split=pow(k,(p-1)//2,p)==1
        if (p%3==1)!=split:continue
        cub=powers(p,3);six=powers(p,6)
        invN=pow(n,-1,p)
        vv=[v for v in cub if (v*v+c)*invN%p in six]
        poles=n%p in six
        if split:
            r=int(sqrt_mod(k,p));rh=r*h%p
            chi=lambda x:pow(x%p,(p-1)//3,p)
            opts={chi(v+rh) if (v+rh)%p else chi(n)*pow(chi(v-rh),-1,p)%p for v in vv}
            if poles:opts.add(1)
        else:
            opts={cube_symbol(v,h,k,p) for v in vv}
            if poles:opts.add((1,0))
        if len(opts)==3:continue
        new=[]
        for i in alive:
            a,b,t=reps[i]
            if t*(a*a+d*b*b)%p==0:new.append(i);continue
            ch=chi((a+b*r)*pow(t,-1,p)) if split else cube_symbol(a,b,k,p)
            if ch in opts:new.append(i)
        if len(new)!=len(alive):stages.append([p,len(new)])
        alive=new
    return alive,stages

def run(row):
    F,n,u,v,c=row
    assert c==u**6+v**6
    primes=SEEDS.get(n)
    if not primes:primes=list(factorint(n))
    d,z=generators(c,n,primes)
    survive,stages=sieve(c,n,d,z)
    return dict(F=F,N=n,U=u,V=v,H=c,D=d,reps=z,stages=stages,survivors=survive)
SEEDS={n:p for n,p,e in map(json.loads,(ROOT.parent/'ternary-brauer-r8'/'factors.jsonl').read_text().splitlines())}
if __name__=='__main__':
    from concurrent.futures import ThreadPoolExecutor
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('group',choices=['control','first','all']);ap.add_argument('--threads',type=int,default=2);args=ap.parse_args()
    if args.group=='control':rows=[[0,164634914,5,44,5**6+44**6]]
    else:rows=json.loads((ROOT.parent/'sextic-fibres-r8'/('ratios-'+args.group+'.json')).read_text())['survivors']
    def job(r):
        out=ROOT/(f'case-{r[0]}-{r[2]}-{r[3]}.json')
        if out.exists():x=json.loads(out.read_text())
        else:
            x=run(r);out.write_text(json.dumps(x,separators=(',',':'))+'\n')
        print(x['F'],x['U'],x['V'],len(x['reps']),len(x['survivors']),flush=True)
    with ThreadPoolExecutor(max_workers=args.threads) as pool:list(pool.map(job,rows))
