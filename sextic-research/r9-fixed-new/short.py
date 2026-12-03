"""Small planted triples with unrestricted squarefree d, followed by necessary local screens."""
from math import gcd,isqrt
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import argparse,json,subprocess
from sympy import factorint,primerange
ROOT=Path(__file__).parent
seeds=[json.loads(x) for x in (ROOT.parent/'ternary-brauer-r8'/'factors.jsonl').read_text().splitlines()]
old={1,2,3,7,11,19,43,67,163}
def make(H):
    rows={}
    for z in range(1,H+1):
        for y in range(2,H+1):
            for x in range(1,y):
                if gcd(gcd(x,y),z)!=1:continue
                m=(x**3+y**3)**2+2*z**6
                d=1
                for p,e in factorint(m).items():
                    if e%2:d*=int(p)
                if d in old:continue
                s=Fraction(x+y,z);a,b=s.as_integer_ratio()
                if (d,a,b) not in rows:
                    k=isqrt(m//d);assert k*k*d==m
                    rows[d,a,b]=[d,a,b,x,y,z,k]
    return list(rows.values())
@lru_cache(None)
def shapes(p,q):
    return [(j,1) for j in range(q)]+[(1,j) for j in range(0,q,p)]
@lru_cache(None)
def prs(q,k):return {pow(i,k,q) for i in range(q)}
@lru_cache(None)
def pols(a,b,p,q):
    out=[]
    for x,y in shapes(p,q):
        u=(a*y)**2;t=x*x
        f=((u+t)*(u*u+14*u*t+t*t)+32*(b*y)**6)%q
        g=(a*a*(u+3*t)**2+32*b**6*y**4)%q
        out.append((f,g))
    return out
@lru_cache(None)
def val(d,p):
    if d%p==0:return 0
    if p==2:
        D=-d if d%4==3 else -4*d
        if D%2==0:return 0
        return 1 if D%8 in (1,7) else -1
    return 1 if pow(-d%p,(p-1)//2,p)==1 else -1
def norm(d,i):
    _,ps,es=seeds[i];f=dict(zip(ps,es));f[2]=f.get(2,0)+1
    return all(e%2==0 or val(d,p)!=-1 for p,e in f.items())
@lru_cache(None)
def possible(n,p,q):
    coeff=32*n
    while coeff%p**6==0:coeff//=p**6
    return {(coeff*v)%q for v in prs(q,6)}
@lru_cache(None)
def allowed_F(d,a,b,p,q):
    return {f for f,g in pols(a,b,p,q) if d*g%q in prs(q,2)}
def filter_(rows,GP):
    alive=[];stages=[(7,49),(13,13),(19,19),(31,31),(3,729),(2,1024),(37,37),(43,43),(61,61),(67,67)]
    for idx,r in enumerate(rows):
        d,a,b=r[:3]
        sel=list(range(437))
        for p,q in stages:
            f=allowed_F(d,a,b,p,q)
            sel=[i for i in sel if f&possible(seeds[i][0],p,q)]
            if not sel:break
        sel=[i for i in sel if norm(d,i)]
        alive.extend((idx,i) for i in sel)
    tests={};needed={}
    for idx,i in alive:
        d,a,b=rows[idx][:3];n,ps,es=seeds[i]
        needed[idx,i]=[(a,b,p) for p,e in zip(ps,es) if p>3 and e%6]
        for key in needed[idx,i]:tests[key]=True
    inp=''.join(f'print(Vec(lift(polrootsmod(({a}^2+x^2)*({a}^4+14*{a}^2*x^2+x^4)+32*{b}^6,{p}))));\n' for a,b,p in tests)
    g=subprocess.run([GP,'-fq'],input=inp,text=True,capture_output=True,check=True);assert not g.stderr,g.stderr
    for k,line in zip(tests,g.stdout.splitlines()):tests[k]=json.loads(line)
    assert len(g.stdout.splitlines())==len(tests)
    survivors=[]
    for idx,i in alive:
        d,a,b=rows[idx][:3];ps=needed[idx,i]
        if not all(any(valres(d*(a*a*(a*a+3*t*t)**2+32*b**6),p) for t in tests[aa,bb,p]) for aa,bb,p in ps):continue
        N=seeds[i][0]
        if not all(allowed_F(d,a,b,p,p)&possible(N,p,p) for p in primerange(5,151)):continue
        survivors.append([rows[idx],i])
    return len(alive),survivors
def valres(y,p):return y%p==0 or pow(y%p,(p-1)//2,p)==1
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('H',type=int);args=ap.parse_args()
    rows=make(args.H);print('rows',len(rows),flush=True)
    n,out=filter_(rows,'/tmp/sextic-pari/usr/bin/gp')
    (ROOT/f'candidates-{args.H}.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
    print('initial filters',n,'after N primes',len(out),'starts',out[:3])
