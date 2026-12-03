"""Factor residuals, apply the all-scale S3 splitting condition, reconstruct positive directions."""
from pathlib import Path
from math import gcd,prod,isqrt
from functools import lru_cache
from fractions import Fraction as F
from sympy import factorint,integer_nthroot
import json,os,shutil,subprocess,sys
ROOT=Path(__file__).parent
GP=os.environ.get('SEXTIC_GP') or shutil.which('gp') or '/tmp/sextic-pari/usr/bin/gp'
def H(x,y):return x**6+y**6+(x+y)**6
def factor(rows):
    ns=sorted(set(row[-1] for row in rows));cmd=''.join(f'ff=factorint({n});print(Vec(ff[,1]~));print(Vec(ff[,2]~));\n' for n in ns)
    out=subprocess.run([GP,'-fq','-s','64M'],input=cmd,text=True,capture_output=True,check=True);assert not out.stderr,out.stderr
    lines=list(map(json.loads,out.stdout.splitlines()));assert len(lines)==2*len(ns)
    return {n:dict(zip(lines[2*i],lines[2*i+1])) for i,n in enumerate(ns)}
def rf(ps):
    pp=sorted(ps)
    cmd=''.join(f'print(Vec(lift(polrootsmod(x^6+1+(x+1)^6,{p}))));\n' for p in pp)
    r=subprocess.run([GP,'-fq'],input=cmd,text=True,capture_output=True,check=True);assert not r.stderr
    rr=list(map(json.loads,r.stdout.splitlines()));assert len(rr)==len(pp)
    for p,xs in zip(pp,rr):
        assert all(H(x,1)%p==0 for x in xs)
        if p not in (2,3,11) and xs:
            x=xs[0];orbit={x,-1-x,pow(x,-1,p),(-1-x)*pow(x,-1,p),-pow(1+x,-1,p),-x*pow(1+x,-1,p)}
            assert len(xs)==6 and set(xs)=={v%p for v in orbit}
    return dict(zip(pp,rr))
def lift(p,e,roots):
    m=p
    for _ in range(1,e):
        new=[]
        for x in roots:
            deriv=6*(x**5+(x+1)**5)%p;n=H(x,1)//m
            if deriv:new.append(x+m*((-n*pow(deriv,-1,p))%p))
            elif n%p==0:new.extend(x+m*j for j in range(p))
        roots=new;m*=p
    return m,roots
def conv(m,z):
    a,b=z,m;t0,t1=0,1;s0,s1=1,0
    while b:
        k,r=divmod(a,b);a,b=b,r;t0,t1=t1,t0+k*t1;s0,s1=s1,s0+k*s1
        yield z*s1-m*t1,s1
def sol(F0,A,B,R,factor,base):
    assert R==(F0**6-A**6-B**6)//42**6
    g=prod(p**(e//6) for p,e in factor.items());K=R//g**6;z=[]
    for p,e in factor.items():
        e%=6
        if not e:continue
        if p==2:continue
        # When p|H and p∤2, neither primitive positive base can vanish.
        q,rr=lift(p,e,base[p])
        if not rr:return dict(Q=[F0,A,B],R=R,K=K,exclude=[p,e])
        z.append((q,rr))
    m=1;v=[0]
    for q,rr in z:
        iv=pow(m,-1,q);v=[w+m*((r-w)*iv%q) for w in v for r in rr];m*=q
    dirs=set()
    for w in v:
        dirs.update((x,y) for x,y in conv(m,w) if 0<x<=y and 2*x*y<m and gcd(x,y)==1)
    hits=[]
    for x,y in dirs:
        h=H(x,y)
        if h%K:continue
        t,ok=integer_nthroot(h//K,6)
        if ok:
            t=int(t);ap=F(42*g,t)
            vals=[F(A),F(B),ap*x,ap*y,ap*(x+y)]
            assert sum(k**6 for k in vals)==F0**6
            dd=1
            for vv in vals:
                from math import lcm
                dd=lcm(dd,vv.denominator)
            zz=[int(dd*vv) for vv in vals]+[dd*F0]
            hits.append(zz)
    return dict(Q=[F0,A,B],R=R,K=K,roots=len(v),directions=len(dirs),bound=isqrt((m-1)//2),hits=hits)
def main(prefix):
    rows=[list(map(int,t.split())) for t in (ROOT/f'{prefix}.txt').read_text().splitlines()]
    fs=factor(rows);ps={p for n,f in fs.items() for p,e in f.items() if e%6 and p>2};roots=rf(ps)
    out=[]
    for f,a,b,n in rows:out.append(sol(f,a,b,n,fs[n],roots))
    (ROOT/f'{prefix}-s3.jsonl').write_text(''.join(json.dumps(s,separators=(',',':'))+'\n' for s in out))
    ss=[x for x in out if not 'exclude' in x]
    print(len(rows),len(ss),'directions',sum(x['directions'] for x in ss),'bounds',min((x['bound'] for x in ss),default=0),max((x['bound'] for x in ss),default=0),'hits',sum(len(x['hits']) for x in ss))
if __name__=='__main__':main(sys.argv[1])
