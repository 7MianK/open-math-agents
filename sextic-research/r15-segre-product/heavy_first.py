"""Unbounded second-row descent for first rows carrying a large part of the gap support."""
from itertools import combinations
from math import prod
import argparse
from collections import Counter
import json
import numpy as np
from sympy import isprime
from free_second import ROOT, factors, classify, eligible, control, local_binary, recover_equal


def classes(ps):
    modulus=1;roots=[0]
    for p in ps:
        assert isprime(p)
        part=[x for x in range(1,p) if pow(x,6,p)==p-1]
        inv=pow(modulus,-1,p)
        roots=[r+modulus*((x-r)*inv%p) for r in roots for x in part]
        modulus*=p
    return modulus,roots


def heavy_shapes(ps,h):
    rad=prod(ps)
    subsets=[]
    for size in range(len(ps)+1):
        for sel in combinations(ps,size):
            m=prod(sel)
            if m*m>=rad and all((m//p)**2<rad for p in sel):subsets.append(sel)
    # For these endpoints all minimal moduli exceed H, giving at most one u
    # per denominator, modulus and projective slope. The integer mask handles equality.
    V=np.arange(1,h+1,dtype=np.int64);shapes=set();nr=0
    for sel in subsets:
        m,roots=classes(sel); assert m>h and m*h<2**63
        nr+=len(roots)
        for z in roots:
            A=z*V%m
            ok=(A>0)&(A<=V); aa=A[ok];vv=V[ok]; primitive=np.gcd(aa,vv)==1
            shapes.update(int(x) for x in (aa[primitive]*(h+1)+vv[primitive]))
    return subsets,nr,shapes


def crt_control():
    gap=71476452047882
    fs=factors(gap);ps=[p for p,e in fs.items() if e%6];bound=40
    _,_,fast=heavy_shapes(ps,bound)
    from math import gcd
    slow={u*(bound+1)+v for v in range(1,bound+1) for u in range(1,v+1) if gcd(u,v)==1
          and prod(p for p in ps if (u**6+v**6)%p==0)**2>=prod(ps)}
    assert fast==slow and (2*(bound+1)+11 in fast or 9*(bound+1)+13 in fast)
    print('CRT support generator matched brute force and retained a planted 7/5 factor',flush=True)


def core(f,e,h):
    delta=f**6-e**6;df=factors(delta);ps=[p for p,i in df.items() if i%6]
    subsets,nr,shapes=heavy_shapes(ps,h)
    stats=Counter();allprimes=set(df)
    OUT=ROOT/f'heavy-{f}-{e}-{h}.jsonl'
    with OUT.open('w',buffering=1) as out:
        for encoded in sorted(shapes):
            u,v=divmod(encoded,h+1);S=u**6+v**6
            good=True
            for p in (2,3,7,19,31,43,67,79,139,223):
                q={2:8,3:9}.get(p,p);a,b=delta,S;valuation=0
                while a%p==0:a//=p;valuation+=1
                while b%p==0:b//=p;valuation-=1
                if (valuation%6,a*pow(b,-1,q)%q) not in local_binary(p):good=False;break
            if not good:stats['local']+=1;continue
            a,b=u*u,v*v; fs=factors(a+b)+factors(a*a-a*b+b*b)
            assert prod(p**i for p,i in fs.items())==S
            allprimes.update(fs)
            fac=sorted((p,(df[p]-fs[p])%6) for p in df.keys()|fs.keys() if (df[p]-fs[p])%6)
            assert all(p%4!=3 for p,_ in fac)
            status,rows=classify(fac);assert status!='local';stats[status]+=1
            if status=='equal':recover_equal(f,e,u,v)
            if status in ('equal','survives'):
                n=prod(p**i for p,i in fac);sq=prod(p for p,i in fac if i%2)
                out.write(json.dumps(dict(f=f,e=e,u=u,v=v,N=n,squarefree=sq,factors=fac,branches=rows,status=status))+'\n')
    assert all(p<2**64 and isprime(p) for p in allprimes)
    print(f'f={f} e={e} H={h} support={ps} minimal_subsets={subsets} CRT_directions={nr} candidate_shapes={len(shapes)} '+json.dumps(dict(stats),sort_keys=True),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('h',type=int);parser.add_argument('f',type=int);parser.add_argument('e',type=int)
    args=parser.parse_args();control();crt_control();core(args.f,args.e,args.h)
