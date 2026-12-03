"""Independent tame-symbol and square-locus verification, with exact primality."""
import argparse
from collections import Counter
import json
import math
from pathlib import Path
import subprocess

ROOT=Path(__file__).parent.resolve()

def multiply(alpha,beta,p):
    a,b=alpha;c,d=beta
    return (a*c-b*d)%p,(a*d+b*c-b*d)%p

def conjugate(alpha,p):
    a,b=alpha
    return (a-b)%p,(-b)%p

def quotient(z,w,p):
    bar=conjugate(w,p)
    n,zero=multiply(w,bar,p)
    assert zero==0 and n
    a,b=multiply(z,bar,p)
    t=pow(n,-1,p)
    return a*t%p,b*t%p

def power(z,n,p):
    r=(1,0)
    while n:
        if n%2:r=multiply(r,z,p)
        z=multiply(z,z,p)
        n//=2
    return r

def patterns(p,e,y,z):
    assert 0<y<p and 0<z<p and (1+y**6+z**6)%p==0
    sq=[(y*y+z*z)%p,(1+z*z)%p,(1+y*y)%p]
    assert all(sq)
    mask=sum((pow(u,(p-1)//2,p)==p-1)<<i for i,u in enumerate(sq))
    # E_p=F_p[J]/(J²+J+1) is a field or a product. The formulas use the
    # same explicit involution in either case, avoiding a chosen root at split p.
    eta=quotient((1,y*y%p),(sq[2],0),p)
    bar=conjugate(eta,p)
    assert multiply(eta,bar,p)[0]
    if p%3==1:
        value=power(quotient(eta,bar,p),(p-1)//3*e,p)
    else:
        assert power(eta,p,p)==bar
        value=power(eta,(p*p-1)//3*e,p)
        assert value==power(quotient(bar,eta,p),(p+1)//3*e,p)
    choices=[(1,0),(0,1),(p-1,p-1)]
    assert value in choices
    return mask,choices.index(value)

def load(file):
    return [json.loads(row) for row in file.read_text().splitlines()]

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--gp',default='gp');args=a.parse_args()
    prior=ROOT.parent/'ternary-brauer-r8'
    rows=load(ROOT/'joint.jsonl');seeds=load(prior/'seeds.jsonl');old=load(prior/'masks.jsonl')
    assert len(seeds)==len(rows)==len(old)==437
    primes=set();split=Counter();changed=0
    for (f,a,b),(n,p,e,pts),(_,old_p,_) in zip(seeds,rows,old):
        assert a+b==f and math.gcd(a,b)==1 and n*42**6==f**6-a**6-b**6
        u=n;val=0
        while u%p==0:u//=p;val+=1
        assert p>3 and val==e and math.gcd(e,6)==1
        assert len(pts)==24
        for i,(y,z) in enumerate(pts):
            mask,cubic=patterns(p,e,y,z)
            assert 8*cubic+mask==i
        primes.add(p);split['split' if p%3==1 else 'inert']+=1;changed+=p!=old_p
    check=subprocess.run([args.gp,'-fq'],input='print(vecmin(apply(isprime,'+str(sorted(primes))+')))\n',
                         text=True,capture_output=True,check=True)
    assert not check.stderr and check.stdout.strip()=='1'
    n,p,e,pts=rows[0]
    print(json.dumps(dict(seeds=len(rows),certified_points=24*len(rows),proven_primes=len(primes),
                          split_type=split,changed_prior_places=changed,
                          first=dict(n=n,p=p,valuation=e,quadratic_zero_cubic_0_1_2=[pts[i] for i in (0,8,16)])),indent=2))
