"""Finite ramified slope masks and complete enumerations for the small-prime controls."""
import argparse
import collections
from fractions import Fraction
import json
import math
from pathlib import Path
import subprocess
from sympy import primerange

HERE = Path(__file__).resolve().parent

def root_count(a,p,k):
    g=math.gcd(p-1,k)
    return g if pow(a%p,(p-1)//g,p)==1 else 0

def counts(p,traces):
    h=math.gcd(3,p-1)
    boundary=root_count(-1,p,6)
    equal=root_count(-pow(2,-1,p),p,6)//h
    curve=p+1-sum(a*m for a,m in zip(traces,(3,6,1)))
    ordered,rem=divmod(curve-3*boundary+2*h*boundary,h*h)
    assert not rem
    finite,rem=divmod(ordered+equal,2)
    assert not rem
    return curve,finite,int(bool(boundary))

def direct(p):
    six=collections.Counter(pow(x,6,p) for x in range(p))
    cubes={pow(x,3,p) for x in range(p)}
    boundary=six[-1%p]
    affine=sum(n*six[(-1-a)%p] for a,n in six.items())
    slopes=set()
    for a in cubes:
        for b in cubes:
            if (a*a+b*b+1)%p==0:
                slopes.add((a+b)%p)
    return affine+boundary,len(slopes),int(bool(boundary))

def data():
    return [json.loads(r) for r in (HERE.parent/'ternary-brauer-r8'/'factors.jsonl').read_text().splitlines()]

def run(gp):
    rows=data()
    small=set(primerange(5,1000))
    primes=small|{p for _,qs,es in rows for p,e in zip(qs,es) if p>3 and e%6}
    source=(HERE/'traces.gp').read_text()+'\n'+''.join(f'traces({p})\n' for p in sorted(primes))
    job=subprocess.run([gp,'-fq'],input=source,capture_output=True,text=True,check=True)
    assert not job.stderr,job.stderr
    records=[json.loads(x) for x in job.stdout.splitlines()]
    assert [p for p,_ in records]==sorted(primes)
    table={p:counts(p,t) for p,t in records}
    for p in small:
        assert table[p]==direct(p),(p,table[p],direct(p))
    output=[]
    for n,qs,es in rows:
        mask=Fraction(1)
        for p,e in zip(qs,es):
            if p>3 and e%6:
                _,finite,infty=table[p]
                mask*=Fraction(finite+infty,p+1)
        output.append([n,mask.numerator,mask.denominator])
    ds=[(Fraction(a,b),n) for n,a,b in output]
    print(json.dumps(dict(seeds=len(rows),primes=len(primes),control_primes=len(small),
          first=dict(n=rows[0][0],masks=[[p,*table[p]] for p in rows[0][1] if p>3],density=str(ds[0][0]),approx=float(ds[0][0])),
          minimum=[float(min(ds)[0]),min(ds)[1]],maximum=[float(max(ds)[0]),max(ds)[1]],
          median=float(sorted(ds)[len(ds)//2][0])),indent=2))
    (HERE/'density.jsonl').write_text(''.join(json.dumps(row)+'\n' for row in output))
    (HERE/'prime-counts.jsonl').write_text(''.join(json.dumps([p,traces,*table[p]])+'\n' for p,traces in records))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--gp',default='gp')
    run(parser.parse_args().gp)
