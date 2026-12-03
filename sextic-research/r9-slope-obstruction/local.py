"""Every-place test for v^2=L*w^6-C, from N and rational T=a/b."""
import argparse
import collections
import json
import math
from pathlib import Path

HERE = Path(__file__).parent
INPUT = HERE.parent / 'ternary-brauer-r8' / 'factors.jsonl'

def small_factors(n):
    fs = set()
    p = 2
    while p*p <= n:
        if n % p == 0:
            fs.add(p)
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        fs.add(n)
    return fs

def strip(n,p):
    e=0
    while n % p == 0:
        n //= p
        e += 1
    return e,n

def square_unit(u,p):
    if p==2:
        return u%8==1
    return pow(u%p,(p-1)//2,p)==1

def allowed(L,C,p):
    l,u=strip(L,p)
    d,v=strip(C,p)
    if l%2==0 and square_unit(u,p) or d%2==0 and square_unit(-v,p):
        return True
    if p==2:
        for e in range(-2,3):
            if (e+d-l)%6:
                continue
            if e==0:
                return (u-v)%8 in ((0,2) if d%2 else (0,1,4))
            m=d+min(e,0)
            unit=(u*2**max(e,0)-v*2**max(-e,0))%8
            return m%2==0 and unit==1
        return False
    if (d-l)%6:
        return False
    if p==3:
        return (u-v)%9 in ((0,3) if d%2 else (0,1,4,7))
    if d%2:
        return pow(v*pow(u,-1,p)%p,(p-1)//math.gcd(p-1,6),p)==1
    if p>=17:
        return True
    squares={z*z%p for z in range(p)}
    return any((u*pow(z,6,p)-v)%p in squares for z in range(1,p))

def run(H):
    seeds=[json.loads(row) for row in INPUT.read_text().splitlines()]
    slopes=[]
    for a in range(0,H+1):
        for b in range(1,H+1):
            if math.gcd(a,b)==1:
                C=a*a+2*b*b
                bpr=small_factors(b*C)-{2,3,5,7,11,13}
                slopes.append((a,b,C,tuple(sorted(bpr))))
    survivors=[]
    reasons=collections.Counter()
    for idx,(N,pr,exps) in enumerate(seeds):
        assert math.prod(p**e for p,e in zip(pr,exps))==N
        bad=sorted({2,3,5,7,11,13}.union(pr))
        for a,b,C,bpr in slopes:
            L=2*N*b*b
            p=next((p for p in bad if not allowed(L,C,p)),None)
            if p is None:
                p=next((p for p in bpr if not allowed(L,C,p)),None)
            if p is not None:
                reasons[p]+=1
            else:
                survivors.append((idx,a,b))
    print('Height',H,'including T=0, positive reduced T:',len(slopes)-1)
    print('Rows',len(seeds)*len(slopes),'eliminated',sum(reasons.values()),'everywhere locally soluble',len(survivors))
    print('Surviving first seed',[(a,b) for idx,a,b in survivors if idx==0])
    print('Surviving T=0:',sum(a==0 for idx,a,b in survivors))
    print('Distinct seeds with survivors',len({idx for idx,a,b in survivors}))
    (HERE/f'local-{H}.jsonl').write_text(''.join(json.dumps(row)+'\n' for row in survivors))
    (HERE/f'reasons-{H}.json').write_text(json.dumps(reasons,sort_keys=True)+'\n')

if __name__=='__main__':
    args=argparse.ArgumentParser()
    args.add_argument('H',type=int)
    run(args.parse_args().H)
