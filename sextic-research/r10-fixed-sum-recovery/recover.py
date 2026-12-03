"""Recover all small-denominator positive fixed-sum parameters from mandatory CRT classes."""
import json,math,subprocess,sys,itertools
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from sympy import factorint,integer_nthroot
ROOT=Path(__file__).parent
SEEDS=[json.loads(x) for x in (ROOT.parent/'ternary-brauer-r8'/'factors.jsonl').read_text().splitlines()]
GP='/tmp/sextic-pari/usr/bin/gp'
def fh(a,b,v,u):
    return (a*a*u*u+v*v)*(a**4*u**4+14*a*a*u*u*v*v+v**4)+32*(b*u)**6
def fftext(a,b):
    return f'(x^2+{a}^2)*(x^4+14*{a}^2*x^2+{a}^4)+32*{b}^6'
def kernel(n,ps,es):
    fact=dict(zip(ps,es));fact[2]=fact.get(2,0)+5
    g=math.prod(p**(e//6) for p,e in fact.items());f={p:e%6 for p,e in fact.items() if e%6}
    assert 32*n==g**6*math.prod(p**e for p,e in f.items())
    return g,f
def base_roots(a,b,pr):
    ff=fftext(a,b);lst=sorted(pr)
    cmd=''.join(f'print(Vec(lift(polrootsmod({ff},{p}))));\n' for p in lst)
    q=subprocess.run([GP,'-fq'],input=cmd,text=True,capture_output=True,check=True);assert not q.stderr
    rr=list(map(json.loads,q.stdout.splitlines()));assert len(rr)==len(lst)
    return dict(zip(lst,rr))
def lift(a,b,p,e,rs):
    m=p
    for j in range(1,e):
        out=[]
        for r in rs:
            deriv=6*r*(r**4+10*a*a*r*r+5*a**4)%p
            f=fh(a,b,r,1)//m
            if deriv:out.append(r+m*(-f*pow(deriv,-1,p)%p))
            elif f%p==0:out.extend(r+m*k for k in range(p))
        rs=out;m*=p
    assert all(fh(a,b,v,1)%m==0 for v in rs)
    return m,rs
def cf(M,z):
    u,v=z,M;t0,t1=0,1;s0,s1=1,0
    while v:
        k,r=divmod(u,v);u,v=v,r
        t0,t1=t1,k*t1+t0;s0,s1=s1,k*s1+s0
        yield z*s1-M*t1,s1
def runone(a,b,n,ps,es,base):
    g,fac=kernel(n,ps,es)
    zs=[]
    for p,e in fac.items():
        q,r=lift(a,b,p,e,base[p])
        if not r:return dict(N=n,exclude=[p,e])
        zs.append((q,r))
    zs.sort(key=lambda t:len(t[1]))
    M=1;rr=[0]
    for m,v in zs:
        inv=pow(M,-1,m);rr=[z+M*((r-z)*inv%m) for z in rr for r in v];M*=m
    assert M*g**6==32*n
    dirs=set()
    for z in rr:
        for v,u in cf(M,z):
            if 0<=v<a*u and 2*v*u<M and math.gcd(v,u)==1:dirs.add((v,u))
    hits=[]
    for v,u in dirs:
        f=fh(a,b,v,u);assert f%M==0
        h,ok=integer_nthroot(f//M,6)
        if ok:
            Z=F(h,g*u);W=Z/b;X=F(a*u-v,2*b*u);Y=F(a*u+v,2*b*u)
            physical=[X/W,Y/W,1/W];assert sum(k**6 for k in physical)==n and X+Y==F(a,b)
            hits.append(dict(v=v,u=u,physical=list(map(str,physical))))
    return dict(N=n,K=M,roots=len(rr),directions=len(dirs),denominator_bound=math.isqrt((M-1)//(2*a)),hits=hits)
def run(a,b,S):
    allps={p for n,ps,es in S for p in kernel(n,ps,es)[1]};bas=base_roots(a,b,allps)
    return [runone(a,b,*row,bas) for row in S]
def plant(a=3,b=2):
    for p,rs in base_roots(a,b,[5,7,11,13,17,19,23,29,31]).items():
        if p<=3:continue
        m,rr=lift(a,b,p,6,rs)
        for r in rr:
            for u in range(1,10000):
                v=r*u%m
                if not 0<v<a*u or math.gcd(v,u)>1:continue
                vals=[a*u-v,a*u+v,2*b*u];total=sum(x**6 for x in vals)
                assert total%p**6==0 and any(x%p for x in vals)
                n=total//p**6;return n,[str(F(v,p)) for v in vals],v,u,p
    raise AssertionError
if __name__=='__main__':
    a,b=3,2;out=run(a,b,SEEDS);(ROOT/'sum-3-2.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
    remain=[x for x in out if 'exclude' not in x]
    print('eligible',len(remain),'roots',sum(r['roots'] for r in remain),'dirs',sum(r['directions'] for r in remain),'bound',min(r['denominator_bound'] for r in remain),max(r['denominator_bound'] for r in remain),'hits',sum(len(r['hits']) for r in remain))
    n,vals,v,u,p=plant();fac=factorint(n);ctrl=run(a,b,[[n,list(fac),list(fac.values())]])[0];assert any(k['physical']==vals for k in ctrl['hits'])
    fac=factorint(164634914);old=run(49,117,[[164634914,list(fac),list(fac.values())]])[0];assert any(k['physical']==['1','44/5','117/5'] for k in old['hits'])
    (ROOT/'controls.json').write_text(json.dumps(dict(new=ctrl,old=old),indent=2)+'\n');print('plant',n,vals,v,u,p)
