"""Primitive projective root test and rational reconstruction for the arithmetic progression."""
from pathlib import Path
from math import gcd,isqrt,prod
from collections import Counter
from fractions import Fraction
import json,subprocess,os,shutil
from sympy import integer_nthroot
ROOT=Path(__file__).resolve().parent
GP=os.getenv('GP') or shutil.which('gp') or '/tmp/sextic-pari/usr/bin/gp'
def H(d,z):return (z-d)**6+z**6+(z+d)**6
def gp(body):
    p=subprocess.run([GP,'-fq','-s','96M'],input=body,text=True,capture_output=True,check=True)
    assert not p.stderr,p.stderr
    return [json.loads(v) for v in p.stdout.splitlines()]
def lift(p,e,rs):
    m=p
    for _ in range(1,e):
        rr=[]
        for r in rs:
            a=6*((r-1)**5+(r+1)**5)%p;b=H(r,1)//m
            if a:rr.append(r+m*(-b*pow(a,-1,p)%p))
            elif b%p==0:rr.extend(r+j*m for j in range(p))
        m*=p;rs=rr
    return m,rs
def recon(m,r):
    a,b,r0,r1,s0,s1=r,m,0,1,1,0
    while b:
        k,rem=divmod(a,b);a,b=b,rem
        r0,r1=r1,r0+k*r1;s0,s1=s1,s0+k*s1
        x=r*s1-m*r1
        if 0<x<s1 and 2*x*s1<m:yield x,s1
def job():
    rows=[list(map(int,s.split())) for s in (ROOT/'targets.txt').read_text().splitlines()]
    rs=sorted({row[-1] for row in rows})
    fcts=gp(''.join(f'ff=factorint({r});print([Vec(ff[,1]~),Vec(ff[,2]~)]);\n' for r in rs))
    fs={r:dict(zip(*ds)) for r,ds in zip(rs,fcts)}
    primes=sorted({p for f in fs.values() for p,e in f.items() if e%6 and p>2})
    got=gp('P=2*x^6+30*x^4+30*x^2+3;\n'+''.join(f'print([isprime({p}),Vec(lift(polrootsmod(P,{p})))]);\n' for p in primes))
    assert all(c==1 for c,r in got)
    roots={p:q[1] for p,q in zip(primes,got)}
    exc=Counter();ok=[];nsearch=0;wins=[]
    with (ROOT/'progressions.jsonl').open('w') as out:
        for F,A,B,R in rows:
            f=fs[R];c=prod(p**(e//6) for p,e in f.items());n=R//c**6
            s=dict(FAB=[F,A,B],R=R,N=n)
            m=1;v=[0]
            for p,e in f.items():
                if p==2 or e%6==0:continue
                q,rr=lift(p,e%6,roots[p])
                if not rr:
                    s['excluded']=[p,e%6];exc[p]+=1;break
                inv=pow(m,-1,q)
                v=[a+m*((b-a)*inv%q) for a in v for b in rr];m*=q
            else:
                pts={u for r in v for u in recon(m,r)}
                s.update(root_directions=len(v),reconstructions=len(pts),height_bound=isqrt((m-1)//2))
                for d,z in pts:
                    h=H(d,z)
                    if h%n:continue
                    t,yes=integer_nthroot(h//n,6)
                    if yes:
                        lam=Fraction(21*c,int(t));bases=[A,B,lam*(z-d),lam*z,lam*(z+d)]
                        assert sum(j**6 for j in bases)==F**6
                        wins.append([F,A,B,d,z,c,int(t)])
                ok.append(s);nsearch+=len(pts)
            out.write(json.dumps(s,separators=(',',':'))+'\n')
    (ROOT/'root-survivors.json').write_text(json.dumps(ok,separators=(',',':'))+'\n')
    print('inputs',len(rows),'split survivors',len(ok),'reconstructed',nsearch,'wins',wins,'lowest',ok[:2],flush=True)
if __name__=='__main__':job()
