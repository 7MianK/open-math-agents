"""Enlarge each mandatory CRT modulus using local primitive charts and sixth-power cosets."""
from math import gcd,prod,isqrt,log
from sympy import primerange,integer_nthroot
import json
from recover import *
def local(a,b,K,p,q):
    sixth={K*pow(i,6,q)%q for i in range(q)}
    af=[x for x in range(q) if fh(a,b,x,1)%q in sixth]
    inf=any(fh(a,b,1,y)%q in sixth for y in range(0,q,p))
    return af,inf
def one(a,b,idx,S,base,budget):
    n,ps,es=S;g,fac=kernel(n,ps,es);K=32*n//g**6;zs={};logr=[]
    for p,e in fac.items():
        q,v=lift(a,b,p,e,base[p]);assert v;zs[p]=[q,v]
    trials=[(2,q) for q in [32,64,128,256,512,1024,2048,4096]]+[(3,q) for q in [9,27,81,243,729,2187]]+[(5,125),(7,343),(11,121),(13,169),(19,361)]+[(p,p) for p in primerange(5,401)]
    extras=[]
    for p,q in trials:
        old,prev=zs.get(p,(1,[0]))
        if q<=old:continue
        r,inf=local(a,b,K,p,q)
        if inf:continue
        if not r:return dict(index=idx,N=n,exclude=[p,q])
        assert all((k%old) in prev for k in r)
        cost=log(len(r)/len(prev))/log(q/old)
        extras.append((cost,p,q,r))
    init=prod(len(v) for q,v in zs.values())
    for c,p,q,r in sorted(extras,key=lambda t:(t[0],-t[2])):
        old,v=zs.get(p,(1,[0]))
        if q<=old:continue
        total=prod(len(vv) for qq,vv in zs.values())
        if total*len(r)//len(v)>budget:continue
        zs[p]=[q,r];logr.append([p,q,len(r)])
    M=1;roots=[0]
    for q,r in sorted(zs.values(),key=lambda z:len(z[1])):
        inv=pow(M,-1,q);roots=[z+M*((v-z)*inv%q) for z in roots for v in r];M*=q
    count=0;hits=[];seen=set()
    for z in roots:
        for v,u in cf(M,z):
            if not 0<=v<a*u or 2*v*u>=M or gcd(v,u)!=1 or (v,u) in seen:continue
            seen.add((v,u));count+=1;f=fh(a,b,v,u);assert f%K==0
            w,ok=integer_nthroot(f//K,6)
            if ok:
                Z=F(w,g*u);W=Z/b;physical=[F(a*u-v,2*b*u)/W,F(a*u+v,2*b*u)/W,1/W]
                assert sum(x**6 for x in physical)==n
                hits.append([v,u,list(map(str,physical))])
    return dict(index=idx,N=n,origroots=init,extra=logr,modulus=M,roots=len(roots),directions=count,
                denominator_bound=isqrt((M-1)//(2*a)),hits=hits)
if __name__=='__main__':
    old=json.loads((ROOT/'sum-3-2.json').read_text());indices=[i for i,r in enumerate(old) if 'exclude' not in r]
    pr={p for i in indices for p in kernel(*SEEDS[i])[1]};base=base_roots(3,2,pr)
    out=[]
    for i in indices:
        x=one(3,2,i,SEEDS[i],base,40000);out.append(x);print(i,x.get('exclude'),x.get('denominator_bound'),flush=True)
    (ROOT/'strong-3-2.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
    ns,vals,v,u,p=plant();fac=factorint(ns);S=[ns,list(fac),list(fac.values())];base=base_roots(3,2,kernel(*S)[1])
    ctrl=one(3,2,-1,S,base,12000);assert any(r[-1]==vals for r in ctrl['hits']);(ROOT/'strong-control.json').write_text(json.dumps(ctrl,indent=2)+'\n')
