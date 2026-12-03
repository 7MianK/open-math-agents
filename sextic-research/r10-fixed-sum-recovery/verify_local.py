#!/usr/bin/env python3
"""Verify 431 all-height exclusions at X+Y=3/2 using only Python's standard library."""
import argparse
import hashlib
import json
from fractions import Fraction
from functools import lru_cache
from math import gcd,prod
from pathlib import Path

def norm_pol(v,u):
    return (9*u*u+v*v)*(81*u**4+126*u*u*v*v+v**4)+2048*u**6

def remainder(a,b,p):
    a=a[:]
    while a and len(a)>=len(b):
        h=len(a)-len(b); c=a[-1]*pow(b[-1],-1,p)%p
        for i,v in enumerate(b):a[h+i]=(a[h+i]-c*v)%p
        while a and a[-1]==0:a.pop()
    return a

@lru_cache(None)
def root_count(p):
    # Frobenius linear-factor count over F_p, with ascending coefficient arrays.
    f=[2777%p,0,1215%p,0,135%p,0,1]
    assert all(sum(c*x**i for i,c in enumerate(f))%p==norm_pol(x,1)%p for x in (0,1,2))
    def mul(a,b):
        if not a or not b:return []
        r=[0]*(len(a)+len(b)-1)
        for i,c in enumerate(a):
            for j,e in enumerate(b):r[i+j]=(r[i+j]+c*e)%p
        while r and r[-1]==0:r.pop()
        return remainder(r,f,p)
    w=[1];x=[0,1];k=p
    while k:
        if k%2:w=mul(w,x)
        x=mul(x,x);k//=2
    w.extend([0]*max(0,2-len(w)));w[1]=(w[1]-1)%p
    while w and not w[-1]:w.pop()
    while w:f,w=w,remainder(f,w,p)
    return len(f)-1

def run(path,selmer_dir):
    v=json.loads(path.read_text());cases=v['cases'];cert=v['prime_certificates']
    digest=hashlib.sha256((''.join(str(r[0])+'\n' for r in cases)).encode()).hexdigest()
    assert digest==v['N_digest']=='77b4bceaad44623511718ccaa22501b3e1caada61fc3b79d0bca850f60d2c277'
    assert len(cases)==len({r[0] for r in cases})==437
    @lru_cache(None)
    def prime(p):
        if p==2:return True
        assert p>2 and p%2
        steps=cert[str(p)]
        assert len({q for q,e,a in steps})==len(steps)
        assert all(2<=q<p and e>0 and 1<a<p for q,e,a in steps)
        assert prod(q**e for q,e,a in steps)==p-1
        for q,e,a in steps:
            assert prime(q) and pow(a,p-1,p)==1 and gcd(pow(a,(p-1)//q,p)-1,p)==1
        return True
    total=[0,0];left=[]
    for idx,r in enumerate(cases):
        if len(r)==1:left.append(idx);continue
        n,typ,p,e=r
        assert prime(p) and e>0
        q=p**e;m=32*n;valuation=0
        while m%p==0:m//=p;valuation+=1
        if typ==0:
            assert valuation%6==e
            if e==1:assert root_count(p)==0
            else:assert q<10**6 and all(norm_pol(t,1)%q for t in range(q))
        elif typ==1:
            assert q<=4096;coeff=m*p**(valuation%6)
            rhs={coeff*pow(t,6,q)%q for t in range(q)}
            assert all(norm_pol(t,1)%q not in rhs for t in range(q))
            assert all(norm_pol(1,t)%q not in rhs for t in range(0,q,p))
        else:raise AssertionError
        total[typ]+=1
    assert total==[424,7] and left==[19,113,192,318,336,394]
    ctrl,*xs=v['positive_control'];x,y,z=map(Fraction,xs)
    assert (x+y)/z==Fraction(3,2) and x**6+y**6+z**6==ctrl
    if selmer_dir:
        for i in left:
            j=json.loads((selmer_dir/f'fixed-3-2-{i}.json').read_text())
            assert [j['a'],j['b'],j['N'],j['d']]==[3,2,cases[i][0],None]
            if i!=336:assert j['remaining']==[]
            else:
                z=json.loads((selmer_dir/'rankzero-3-2-336.json').read_text())
                assert j['remaining'] and all(b for a,b in j['remaining'])
                assert z['outputs'][1][:2]==[0,0] and z['outputs'][2][0]==1
                a2,a4,a6=j['curves'][1]['model']
                assert z['curve']==[0,a2,0,a4,a6]
        print('All six indices match independent Selmer certificates. Verify those certificates with their verifier.')
    print('Verified 424 mandatory-root exclusions and 7 projective-chart exclusions. Remaining indices:',left)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('certificate',nargs='?',type=Path,default=Path(__file__).with_name('fixed-3-2-local-cert.json'))
    p.add_argument('--selmer-dir',type=Path);args=p.parse_args();run(args.certificate,args.selmer_dir)
