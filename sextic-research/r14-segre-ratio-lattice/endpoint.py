"""Recover unbounded endpoint shapes in a large model-dependent rectangle after the joint cubic sieve."""
from build import ROOT,GP,gp,factors
from recover import intervals
from itertools import combinations
from math import prod,gcd,isqrt
from sympy import integer_nthroot
import json,sys
def cubclass(a,ps):
    k=1
    for p in set(ps)|{2}:
        j=0
        while a%p==0:a//=p;j+=1
        k*=p**(j%3)
    assert a==1
    return k
def run(cap,beta):
    state=json.loads((ROOT/'inverse-models.json').read_text());live=[];ps=set();status=[]
    for i,j,K,ff,labels in state['live']:
        f=dict(ff);adm=[(a,b) for a,b in labels if not({cubclass(a,f),cubclass(b,f)}&{1,2,4})]
        if adm:live.append([i,j,K,ff,adm]);ps.update(p for p,e in ff if p>3)
        status.append([i,j,len(adm)])
    primes=sorted(ps);src=dict(zip(primes,gp([f'print(Vec(lift(polrootsmod(x^3-1,{p}))));' for p in primes]),strict=True));out=[]
    for i,j,K,ff,ls in live:
        fac=[(p,e) for p,e in ff if p>3]
        options=(z for n in range(len(fac)+1) for z in combinations(fac,n) if prod(len(src[p]) for p,e in z)<=cap)
        sel=max(options,key=lambda z:prod(p**e for p,e in z));M=prod(p**e for p,e in sel);H=beta*isqrt(M);nrt=prod(len(src[p]) for p,e in sel)
        sq=[];ct=0;exact=0
        for a,b in ls:
            for neg,pos in [(a,b),(b,a)]:
                roots=[0];mid=1
                for p,e0 in sel:
                    m=p;rs=src[p][:]
                    for ee in range(1,e0):
                        rs=[u+m*(-((u**3-1)//m)*pow(3*u*u,-1,p)%p) for u in rs];m*=p
                    if pos%p==0:rs=[-u%m for u in rs]
                    S=-1 if pos%p==0 else 1
                    assert all((u**3-S)%m==0 for u in rs)
                    roots=[x+mid*((u-x)*pow(mid,-1,m)%m) for x in roots for u in rs];mid*=m
                assert mid==M
                for r in roots:
                    for e,f in intervals(M,r,H):
                        ct+=1
                        if e==f or gcd(e,f)!=1:continue
                        diff=f**3-e**3;su=f**3+e**3
                        if diff%neg or su%pos:continue
                        if not all(integer_nthroot(z,6)[1] for z in (diff//neg,su//pos)):continue
                        exact+=1;D=f**6-e**6;assert D%K==0
                        h,yes=integer_nthroot(D//K,6);assert yes
                        sq.append([f,e,int(h)])
        out.append([i,j,K,ls,M,H,nrt,ct,exact,sq])
    (ROOT/'endpoint-search.json').write_text(json.dumps(dict(status=status,records=out),separators=(',',':'))+'\n')
    print('live shapes',len(out),'labels',sum(len(r[3]) for r in out),'height extrema',min(r[5] for r in out),max(r[5] for r in out),'visits',sum(r[-3] for r in out),'actual hits',[(r[0],r[1],r[-1]) for r in out if r[-1]])
if __name__=='__main__':run(*map(int,sys.argv[1:]))
