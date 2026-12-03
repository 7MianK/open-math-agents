"""All-height cubic Kummer descent on D+sqrt(-33) v, for the S3-split sextic."""
from pathlib import Path
from functools import lru_cache
from math import gcd,prod
import json,subprocess,sys
from sympy import primerange,sqrt_mod,factorint
from split import ROOT,GP,H,rf
def label(A,p):
    return A%p
def vb(x,y):return x*y*(x+y)
def DD(x,y):return (x-y)*(2*x+y)*(x+2*y)
def mul(z,w):a,b=z;c,e=w;return a*c-33*b*e,a*e+b*c
def prepare(ps):
    # For split primes, store a generator of the square of one prime above p.
    ps=sorted(set(ps)-{2,3,11});P=str(ps)
    cmd=f'K=bnfinit(y^2+33,1);print([K.cyc,bnfcertify(K),K.tu[1]]); P={P};for(i=1,#P,p=P[i];T=idealprimedec(K,p);if(#T!=2,error("not split"));W=bnfisprincipal(K,idealpow(K,T[1],2),3);if(W[1]!=[0,0]~,error("not principal"));a=lift(nfbasistoalg(K,W[2]));print([p,polcoef(a,0),polcoef(a,1)]));\n'
    q=subprocess.run([GP,'-fq','-s','64M'],input=cmd,text=True,capture_output=True,check=True);assert not q.stderr,q.stderr
    rows=list(map(json.loads,q.stdout.splitlines()));assert rows.pop(0)==[[2,2],1,2]
    out={}
    for p,a,b in rows:
        assert a*a+33*b*b==p*p and gcd(a,b)==1
        out[p]=(a,b)
    assert set(out)==set(ps);return out
def classes(n,factor,gens):
    z=1;f=dict(factor);f[2]=f.get(2,0)+1
    for p in (2,3,11):z*=p**((2*f.pop(p,0))%3)
    out=[(z,0)]
    for p,e in f.items():
        e=(2*e)%3
        if not e:continue
        u,v=gens[p]
        if e==2:u,v=mul((u,v),(u,v))
        out=[mul(g,(u,j*v)) for g in out for j in (-1,1)]
    for a,b in out:
        # 2N and the norm of each representative agree modulo cubes.
        from fractions import Fraction
        from sympy import integer_nthroot
        r=Fraction(a*a+33*b*b,2*n)
        assert integer_nthroot(r.numerator,3)[1] and integer_nthroot(r.denominator,3)[1]
    return out
@lru_cache(None)
def powset(p):return {pow(j,6,p) for j in range(p)}
def cubic(a,b,p):
    m=(p*p-1)//3;u,v=1,0;a%=p;b%=p
    while m:
        if m&1:u,v=(u*a-33*v*b)%p,(u*b+v*a)%p
        a,b=(a*a-33*b*b)%p,2*a*b%p;m//=2
    return u,v
@lru_cache(None)
def table(p,nmod):
    k=(-33)%p;split=pow(k,(p-1)//2,p)==1
    if split!=(p%3==1):return None
    root=int(sqrt_mod(k,p)) if split else 0
    chi=lambda s:pow(s%p,(p-1)//3,p)
    allowed=set()
    for x,y in [(t,1) for t in range(p)]+[(1,0)]:
        h=H(x,y)%p
        if h*pow(nmod,-1,p)%p not in powset(p):continue
        a=DD(x,y);b=vb(x,y)
        if split:
            u,w=(a+b*root)%p,(a-b*root)%p
            sy=chi(u) if u else chi(2*nmod)*pow(chi(w),-1,p)%p
        else:sy=cubic(a,b,p)
        allowed.add(sy)
    return split,root,allowed
def val(x,p):
    assert x
    e=0
    while x%p==0:x//=p;e+=1
    return e,x
def atdiv(p,n,droots,points):
    # Both prime-adic components are split (the mandatory H roots exist).
    z=int(sqrt_mod(-33,p));nu,un=val(n,p);assert nu%6
    chi=lambda u:pow(u%p,(p-1)//gcd(3,p-1),p)
    allowed=set()
    for x in droots:
        a=DD(x,1);b=vb(x,1);cs=[(a+b*z)%p,(a-b*z)%p]
        assert (cs[0]==0)^(cs[1]==0)
        j=0 if cs[0] else 1;u=cs[j];ss=[None,None]
        ss[j]=(0,chi(u));ss[1-j]=(nu%3,chi(2*un*pow(u,-1,p)))
        allowed.add(tuple(ss))
    keep=[]
    for i,(a,b) in points:
        zeros,_=val(a*a+33*b*b,p);r=z;m=p
        for _ in range(zeros):
            r+=m*(-((r*r+33)//m)*pow(2*r,-1,p)%p);m*=p
        point=[]
        for h in [(a+b*r)%m,(a-b*r)%m]:
            v,u=val(h,p);point.append((v%3,chi(u)))
        if tuple(point) in allowed:keep.append((i,(a,b)))
    return keep
def screen(n,f,gens,roots):
    reps=classes(n,f,gens);live=list(enumerate(reps));log=[]
    for p in primerange(5,401):
        if p==11 or n%p==0:continue
        t=table(int(p),n%p)
        if t is None:continue
        split,r,ok=t
        if len(ok)==3:continue
        keep=[]
        for i,(a,b) in live:
            assert (a*a+33*b*b)%p
            value=pow((a+b*r)%p,(p-1)//3,p) if split else cubic(a,b,p)
            if value in ok:keep.append((i,(a,b)))
        if len(keep)<len(live):log.append([int(p),'good',len(keep)])
        live=keep
        if not live:break
    if live:
        for p,e in f.items():
            if p in (2,3,11) or e%6==0:continue
            keep=atdiv(p,n,roots[p],live)
            if len(keep)<len(live):log.append([int(p),'divisor',len(keep)])
            live=keep
            if not live:break
    return dict(N=n,reps=reps,stages=log,remaining=[i for i,z in live])
def run(prefix):
    rr=[json.loads(l) for l in (ROOT/f'{prefix}-s3.jsonl').read_text().splitlines()]
    rr=[r for r in rr if 'exclude' not in r]
    ns=[r['K'] for r in rr]
    from split import factor
    fs=factor([[n] for n in ns])
    ps={p for n in ns for p in fs[n] if p not in (2,3,11)}
    gen=prepare(ps);roots=rf(ps)
    out=[]
    for r in rr:
        z=screen(r['K'],fs[r['K']],gen,roots);z['Q']=r['Q'];out.append(z)
    (ROOT/f'{prefix}-elements.jsonl').write_text(''.join(json.dumps(r,separators=(',',':'))+'\n' for r in out))
    print('inputs',len(rr),'excluded',sum(not r['remaining'] for r in out),'remain',sum(len(r['remaining']) for r in out))
if __name__=='__main__':run(sys.argv[1])
