"""Enumerate v+sqrt(-C) modulo cubes, as exact elements of an imaginary quadratic field."""
from descent import *
from itertools import product
from functools import reduce
from fractions import Fraction
import sys

def generators(a,b,n=N,seed_primes=SEED_PRIMES):
    c=a*a+2*b*b;l=2*n*b*b
    fc=factorint(c)
    d=prod(int(p)for p,e in fc.items()if e%2)
    assert d not in (1,3), "cubic unit enumeration assumes the units are ±1"
    pri=sorted({2,*seed_primes,*map(int,fc),*map(int,factorint(b))})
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

def certify(a,b):
    d,z=generators(a,b)
    return dict(a=a,b=b,d=d,alphas=z)

if __name__=='__main__':
    root=HERE.parent/'r9-slope-map'
    inputs=[(int(p.stem.split('-')[1]),int(p.stem.split('-')[2])) for p in root.glob('everywhere-*-*.json')]
    fresh='--fresh' in sys.argv[1:]
    requested=[x for x in sys.argv[1:] if x!='--fresh']
    if requested:inputs=[tuple(map(int,requested))]
    inputs.sort()
    for a,b in inputs:
        path=HERE/f'classes-{a}-{b}.json'
        if fresh or not path.exists():path.write_text(json.dumps(certify(a,b),separators=(',',':'))+'\n')
        print(a,b,len(json.loads(path.read_text())['alphas']),flush=True)
