"""Elementary 3-isogeny image bounds in quadratic fields for the two cubic covariants."""
from functools import lru_cache
from itertools import product
from math import gcd,prod,isqrt
from pathlib import Path
import sys,json
from sympy import sqrt_mod, factorint
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'r9-free-ratio-descent'))
from descent_ratio import gp,val,SEEDS
from ramified import components
from sieve import cube_symbol

@lru_cache(None)
def generators(D,primes):
    setup=f'K=bnfinit(x^2-({D}));P={list(primes)};F=vector(#P,i,idealprimedec(K,P[i]));'
    meta=gp(setup+'print(K.cyc);for(i=1,#P,print([P[i],F[i][1].e,F[i][1].f,Vec(bnfisprincipal(K,F[i][1],0))]));')
    cyc,parts=meta[0],meta[1:]
    # The list passed in includes only split primes allowed a nonzero exponent mod 3.
    assert all(e==f==1 for p,e,f,g in parts)
    code=[setup,'print(bnfcertify(K)); U=idealhnf(K,1);']
    for selections in product((0,1,2),repeat=len(parts)):
        cls=[0]*len(cyc)
        for (p,e,f,g),n in zip(parts,selections):
            cls=[(c+(n-((-n)%3))*j)%m for c,j,m in zip(cls,g,cyc)]
        choices=[]
        for c,m in zip(cls,cyc):
            div=gcd(3,m)
            if c%div:break
            mod=m//div
            j=(-c//div)*pow(3//div,-1,mod)%mod if mod>1 else 0
            choices.append([j+h*mod for h in range(div)])
        else:
            for js in product(*choices):
                script=f'v={list(selections)};jj={list(js)};ii=U;for(i=1,#P,ii=idealmul(K,ii,idealpow(K,F[i][1],v[i]));ii=idealmul(K,ii,idealpow(K,F[i][2],(-v[i])%3)));j=U;for(i=1,#jj,j=idealmul(K,j,idealpow(K,K.gen[i],jj[i],1),1));aa=bnfisprincipal(K,idealmul(K,ii,idealpow(K,j,3)),3);if(aa[1]!=0*aa[1],error("nonprincipal"));z=nfbasistoalg(K,aa[2]);'
                if D>0:script+='for(h=0,2,w=lift(z*K.fu[1]^h);t=denominator(w);print([t*polcoef(w,0),t*polcoef(w,1),t]));'
                else:script+='w=lift(z);t=denominator(w);print([t*polcoef(w,0),t*polcoef(w,1),t]);'
                code.append(script)
    vals=gp('\n'.join(code))
    assert vals[0]==1 and len(vals)>1
    return vals[1:]

@lru_cache(None)
def cubes(q):return {pow(i,3,q) for i in range(q)}
def small(abt,D,k,p,e):
    a,b,t=abt; L=[(k*t)**2 *j for j in [b,3*a,3*D*b,D*a]]
    common=min(val(z,p)[0] for z in L if z)
    m=p**e
    a,b,c,d=[(z//(p**(3*(common//3))))%m for z in L]; ok=cubes(m)
    return any((((a*x+b)*x+c)*x+d)%m in ok for x in range(m)) or any((((d*y+c)*y+b)*y+a)%m in ok for y in range(0,m,p))
def testbig(abt,D,k,p):
    if p<=3:return True
    a,b,t=abt; m,u=val(k,p)
    if D%p==0:return True  # handled by smaller-prime tests when feasible
    split=pow(D%p,(p-1)//2,p)==1
    if not split:
        if p%3==1 or m%3==0:return True
        # At an inert p with 3 not dividing m, val(y)<m so the local class is trivial.
        e=min(val(z,p)[0] for z in (a,b) if z)
        a//=p**e;b//=p**e;t0,ut=val(t,p)
        return (e-t0)%3==0 and cube_symbol(a,b,D%p,p)==(1,0)
    z=int(sqrt_mod(D%p,p));(v,w),_=components(-D,p,z,a,b,t)
    if m%3==0:return v==0
    if p%3==2:return True
    chi=lambda z:pow(z%p,(p-1)//3,p)
    out=(v,chi(w))
    u0=chi(2*z*u)
    return out in {(0,1),(m%3,u0),(-m%3,pow(u0,-1,p))}
def images(D,k,coeffpr):
    allpr={2,3,*coeffpr,*map(int,factorint(abs(D)))}
    split=[]
    for p in sorted(allpr):
        if val(2*k,p)[0]%3==0:continue
        if p==2:
            if D%8==1:split.append(p)
        elif pow(D%p,(p-1)//2,p)==1:split.append(p)
    gens=generators(D,tuple(split))
    live=gens.copy();stages=[['generators',len(live)]]
    tests=[(2,10),(3,7),(5,3),(7,3),(13,2),(19,2)]+[(p,1) for p in sorted(allpr) if 19<p<100000]
    for p,e in tests:
        live=[r for r in live if small(r,D,k,p,e)]
        stages.append([p,e,len(live)])
    for p in sorted(allpr):
        live=[r for r in live if testbig(r,D,k,p)]
        stages.append([p,'unit',len(live)])
    assert [1,0,1] in live,(D,k,live)
    return dict(D=D,k=k,split=split,stages=stages,live=live)
def case(f,u,v):
    path=HERE.parent/'r9-free-ratio-descent'/f'case-{f}-{u}-{v}.json'
    r=json.loads(path.read_text());d,n=r['D'],r['N'];h=isqrt(r['H']//d)
    ret=[]
    for tag,k in [('real',d*n),('imag',h*n)]:
        D=-d
        D1=3*d if d%3 else d//3
        k1=(3 if d%3 else 9)*k
        ps={*SEEDS[n],*map(int,factorint(d*h)),2,3}
        ans=(images(D,k,ps),images(D1,k1,ps));print(f,u,v,tag,len(ans[0]['live']),len(ans[1]['live']),flush=True)
        ret.append(ans)
    (HERE/f'selmer-{f}-{u}-{v}.json').write_text(json.dumps(ret)+'\n')
if __name__=='__main__':case(*(map(int,sys.argv[1:])))
