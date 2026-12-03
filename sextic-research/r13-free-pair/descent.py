"""Exact Gaussian sixth-power descent for two unbounded missing rational bases."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import product
import json
from math import gcd,isqrt,prod
from pathlib import Path
import subprocess
from sympy import sqrt_mod
ROOT=Path(__file__).resolve().parent

def factors(gp,ns):
    s='one(n)={my(f=factor(n));print([n,Vec(f[,1]),Vec(f[,2])]);};\n'
    s+=''.join(f'one({n});\n' for n in ns)
    r=subprocess.run([gp,'-fq','-s','192M'],input=s,text=True,capture_output=True,check=True)
    assert not r.stderr,r.stderr
    rows=[json.loads(x) for x in r.stdout.splitlines()]
    assert [x[0] for x in rows]==list(ns)
    return {n:list(zip(p,e)) for n,p,e in rows}

def multiply(z,w):
    a,b=z;c,d=w
    return a*c-b*d,a*d+b*c
def power(z,e):
    out=(1,0)
    while e:
        if e&1:out=multiply(out,z)
        z=multiply(z,z);e//=2
    return out
@lru_cache(maxsize=None)
def corn(p):
    if p==2:return (1,1)
    t=int(sqrt_mod(-1,p));a,b=p,min(t,p-t)
    while b*b>p:a,b=b,a%b
    c=isqrt(p-b*b);assert c*c+b*b==p
    return (b,c)
def allocations(fac):
    zz=[(1,0)]
    for p,e in fac:
        a,b=power(corn(p),e)
        signs=((a,b),) if p==2 else ((a,b),(a,-b))
        zz=[multiply(z,w) for z in zz for w in signs]
    return zz
@lru_cache(maxsize=None)
def local_chart(p,e):
    q=p**e
    good={pow(i,3,q) for i in range(q)}
    dirs=[power((i,1),6) for i in range(q)]+[power((1,i),6) for i in range(0,q,p)]
    return good,[(x%q,y%q) for x,y in dirs]
@lru_cache(maxsize=400000)
def obstructed(p,e,a,b):
    q=p**e;good,dirs=local_chart(p,e)
    return not any((a*x-b*y)%q in good and (a*y+b*x)%q in good for x,y in dirs)

def screen(a,b,fac):
    for p in (7,13,19,31,37,43,61,67,73,79,97,103,109,127,151,157,163,181,193,199):
        if obstructed(p,1,a%p,b%p):return ['chart',p,1]
    for p,e in [(3,3),(7,2),(13,2),(3,6),(19,2),(7,3),(13,3),(31,2)]:
        if obstructed(p,e,a%(p**e),b%(p**e)):return ['chart',p,e]
    for p,e in fac:
        if p%12!=1:continue
        # At one split prime alpha vanishes. The primitive generator at the
        # other prime must be a unit, since both original coordinates cannot vanish.
        h,k=corn(p);r=h*pow(k,-1,p)%p
        one,two=(a+b*r)%p,(a-b*r)%p
        assert bool(one)!=bool(two)
        u=(one or two)*pow(2,-1,p)%p
        if pow(u,(p-1)//3,p)!=1:return ['ram',p]
    return None

def certify_primes(gp,ps):
    primes=sorted(ps)
    batches=[primes[i:i+1000] for i in range(0,len(primes),1000)]
    script=''.join(f'print(vecmin(apply(p->isprime(p),{batch})));\n' for batch in batches)
    r=subprocess.run([gp,'-fq','-s','64M'],input=script,capture_output=True,text=True,check=True)
    assert not r.stderr and r.stdout.splitlines()==['1']*len(batches),r.stderr


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--gp',default='gp');ap.add_argument('label');args=ap.parse_args()
    ts=[list(map(int,line.split())) for line in (ROOT/f'targets-{args.label}.txt').read_text().splitlines()]
    controls=[(1,2,1),(3,5,1),(44,117,5),(356,2049,1)]
    for x,y,w in controls:
        n=(x**6+y**6)//w**6
        assert n*w**6==x**6+y**6
        ts.append([-x,-y,-w,0,n])
    ns=sorted({t[-1] for t in ts});ff=factors(args.gp,ns)
    certify_primes(args.gp,{p for f in ff.values() for p,e in f})
    counts=Counter();examples=[]
    with (ROOT/f'descent-{args.label}.jsonl').open('w',buffering=1) as fp:
        for target in ts:
            n=target[-1];fac=ff[n]
            assert prod(p**e for p,e in fac)==n
            small=[(p,e%6) for p,e in fac if e%6];bad=next((p for p,e in small if p%4==3 or p==2 and e>1),None)
            status={'target':target,'fac':fac}
            if bad:
                status['inert']=bad
            else:
                status['classes']=[[a,b,screen(a,b,small)] for a,b in allocations(small)]
            passed=sum(1 for a,b,r in status.get('classes',[]) if r is None)
            if target[0]<0:assert passed>0,target
            else:
                counts['targets']+=1
                counts['inert' if bad else 'allocation rows']+=1;counts['allocations']+=len(status.get('classes',[]))
                if passed:counts['global survivors']+=1;counts['undecided allocations']+=passed;examples.append(target)
            fp.write(json.dumps(status,separators=(',',':'))+'\n')
    print(dict(counts));print('first retained targets',examples[:10]);print('controls',controls)
if __name__=='__main__':main()
