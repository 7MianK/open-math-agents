"""Fix one primitive row and use unconditional descents for the free second row."""
import argparse
from collections import Counter
from functools import cache
from math import gcd, prod
from pathlib import Path
import json
import sys
import numpy as np
from sympy import factorint, isprime, integer_nthroot

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'r13-free-pair'))
import descent
import split
import joint


@cache
def local_binary(p):
    q={2:16,3:9}.get(p,p)
    mods={2:8,3:9}.get(p,p)
    units={pow(i,6,q) for i in range(q) if i%p}
    sixth={pow(i,6,q) for i in range(q)}
    vals=set()
    for x in units:
        for y in sixth:
            v=0;u=(x+y)%q;assert u
            while u%p==0:v+=1;u//=p
            vals.add((v%6,u%mods))
    return vals


def eligible(n):
    for p in (2,3,7,19,31,43,67,79,139,223):
        v=0;u=n
        while u%p==0:u//=p;v+=1
        if (v%6,u%({2:8,3:9}.get(p,p))) not in local_binary(p):return False
    return True


def recover_equal(f,e,u,v):
    gap=f**6-e**6;shape=2*(u**6+v**6);g=gcd(gap,shape)
    a,an=integer_nthroot(gap//g,6);b,bn=integer_nthroot(shape//g,6)
    assert an and bn
    xs=(a*u,a*u,a*v,a*v,b*e,b*f)
    assert min(xs)>0 and gcd(*xs)==1 and sum(x**6 for x in xs[:5])==xs[5]**6
    print('FOUND',*xs,flush=True)
    return xs


def classify(fac):
    n=prod(p**e for p,e in fac)
    if n==2:return 'equal',[]
    if not eligible(n):return 'local',[]
    rows=[(a,b) for a,b in split.allocations(fac) if split.tryrow(a,b,fac,False) is None]
    if not rows:return 'coprime factors',[]
    gs=[(a,b) for a,b in descent.allocations(fac) if descent.screen(a,b,fac) is None]
    if not gs:return 'Gaussian',[]
    alive=[]
    for a,b in rows:
        g=[z for z in descent.allocations([(p,e) for p,e in fac if not a%p]) if joint.test(z,b,True) is None]
        if not g:continue
        k=[z for z in joint.ereps([(p,e) for p,e in fac if not b%p]) if joint.test(z,a,False) is None]
        if k:alive.append([a,b])
    return ('survives' if alive else 'joint'),alive


def factors(value):
    return Counter({int(p):int(e) for p,e in factorint(value).items()})


def local_rows(f,e,height):
    delta=f**6-e**6
    tests=[]
    for p in (2,3,7,19,31,43,67,79,139,223):
        modulus={2:16,3:9}.get(p,p)
        units={2:8,3:9}.get(p,p)
        allowed=np.zeros(modulus,dtype=bool)
        dv=0; d=delta
        while d%p==0: d//=p;dv+=1
        for residue in range(1,modulus):
            val=0; b=residue
            while b%p==0: b//=p;val+=1
            allowed[residue]=((dv-val)%6,d*pow(b,-1,units)%units) in local_binary(p)
        ps=np.array([pow(i,6,modulus) for i in range(height+1)],dtype=np.int64)
        tests.append((modulus,allowed,ps))
    arr=np.arange(height+1,dtype=np.int64)
    for v in range(1,height+1):
        idx=arr[1:v+1]
        for q,ok,px in tests:
            idx=idx[ok[(px[idx]+px[v])%q]]
            if not len(idx):break
        if len(idx):
            for u in idx[np.gcd(idx,v)==1]:yield int(u),v


def totients(height):
    phi=list(range(height+1))
    for p in range(2,height+1):
        if phi[p]==p:
            for n in range(p,height+1,p):phi[n]-=phi[n]//p
    return sum(phi[1:])


def run(f,e,height,path):
    df=factors(f**6-e**6);stats=Counter();total=totients(height);used=0;primes=set(df)
    assert all(p%4!=3 or v%6==0 for p,v in df.items())
    with path.open('w',buffering=1) as out:
        for u,v in local_rows(f,e,height):
            used+=1
            d=u**6+v**6;aa,bb=u*u,v*v
            fs=factors(aa+bb)+factors(aa*aa-aa*bb+bb*bb)
            assert prod(p**i for p,i in fs.items())==d
            primes.update(fs)
            fac=sorted((p,(df[p]-fs[p])%6) for p in set(df)|set(fs) if (df[p]-fs[p])%6)
            assert all(p%4!=3 for p,_ in fac)
            status,rows=classify(fac);assert status!='local';stats[status]+=1
            if status=='equal':recover_equal(f,e,u,v)
            if status in ('equal','survives'):
                n=prod(p**i for p,i in fac);sq=prod(p for p,i in fac if i%2)
                out.write(json.dumps(dict(f=f,e=e,u=u,v=v,N=n,squarefree=sq,factors=fac,branches=rows,status=status))+'\n')
    assert all(p<2**64 and isprime(p) for p in primes)
    stats['local']=total-used
    print(f'f={f} e={e} first_height={height} total={sum(stats.values())} '+json.dumps(dict(stats),sort_keys=True),flush=True)


def control():
    # The seeded target has second shape (9,13) at unrestricted scale 7/5.
    source=(2**6+11**6)*(9**6+13**6)*7**6//5**6
    first=2**6+11**6
    a=factors(source);b=factors(first)
    fac=sorted((p,(a[p]-b[p])%6) for p in a.keys()|b.keys() if (a[p]-b[p])%6)
    assert classify(fac)[0]=='survives'
    assert classify([(2,1)])[0]=='equal'
    print('retained planted distinct free pair and exceptional equal-pair class 2',flush=True)


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('H',type=int);ap.add_argument('f',type=int);ap.add_argument('e',type=int)
    args=ap.parse_args();control();run(args.f,args.e,args.H,ROOT/f'free-{args.f}-{args.e}-{args.H}.jsonl')

if __name__=='__main__':main()
