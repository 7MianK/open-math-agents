"""Independent counting by Mobius inversion and floor sums, plus direct searches."""
from collections import Counter,defaultdict
from functools import cache
from hashlib import sha256
from itertools import product
from math import gcd,prod
from pathlib import Path
import json
import os
import shutil
import subprocess
from sympy import primerange
from pairs import make,lattice

HERE=Path(__file__).resolve().parent
H,D=4000,100000

def floor_sum(n,m,a,b):
    # Sum floor((a*i+b)/m) for i=0..n-1, including negative a,b.
    ans=0
    while n:
        t,a=divmod(a,m);ans+=t*n*(n-1)//2
        t,b=divmod(b,m);ans+=t*n
        y=a*n+b
        if y<m:break
        n,b=divmod(y,m);m,a=a,m
    return ans

primes=[int(p) for p in primerange(5,D+1) if p%4==1]
def all_denominators(k=0,den=1,fac=()):
    if den>1:yield den,fac
    for i in range(k,len(primes)):
        p=primes[i];m=den*p;e=1
        if m>D:break
        while m<=D:
            yield from all_denominators(i+1,m,(*fac,(p,e)))
            m*=p;e+=1

def independent_initial_roots():
    gp=os.getenv('GP') or shutil.which('gp') or '/tmp/sextic-pari/usr/bin/gp'
    src='f=x^6+1;\n'+''.join(f'print(Vec(lift(polrootsmod(f,{p}))));\n' for p in primes)
    ret=subprocess.run([gp,'-fq'],input=src,text=True,capture_output=True,check=True)
    assert not ret.stderr
    return dict(zip(primes,map(json.loads,ret.stdout.splitlines()),strict=True))

def raw_small(h,limit):
    rows=[]
    for d in range(2,limit+1):
        power=d**6;seen=defaultdict(list)
        for v in range(1,d*h+1):
            q=pow(v,6,power)
            seen[q].append(v)
            for u in seen.get((-q)%power,()):
                if gcd(gcd(u,v),d)==1:
                    rows.append(((u**6+v**6)//power,u,v,d))
    return sorted(rows)

def gaussian_control():
    d=5**7;a,b=1,0
    for _ in range(42):a,b=2*a-b,a+2*b
    u,v=sorted((abs(a),abs(b)))
    assert u*u+v*v==d**6 and gcd(u*v,d)==1
    m=d**6;r=(u*pow(v,-1,m))%m
    assert pow(r,6,m)==m-1 and (u,v) in set(lattice(m,r,v))
    return dict(d=d,u=u,v=v,n=(u**6+v**6)//m)

def main():
    base_roots=independent_initial_roots()
    @cache
    def lifted(p,e):
        rr=base_roots[p];assert len(rr)==gcd(6,p-1)
        m=p
        for _ in range(6*e-1):
            rr=[r+m*(-((r**6+1)//m)*pow(6*r**5,-1,p)%p) for r in rr]
            m*=p
        return rr
    path=HERE/'pairs-4000-100000.tsv'
    rows=[tuple(map(int,line.split())) for line in path.read_text().splitlines()]
    assert rows==sorted(set(rows))
    cn=Counter(d for n,u,v,d in rows)
    for n,u,v,d in rows:
        assert 0<u<=v<=H*d and 2<=d<=D and gcd(gcd(u,v),d)==1 and n*d**6==u**6+v**6
    ns=branches=0
    for d,f in all_denominators():
        ns+=1;M=d**6;bound=H*d
        ps=[p for p,e in f];ms=[p**(6*e) for p,e in f]
        cr=[M//m*pow(M//m,-1,m) for m in ms]
        terms=[(prod(p for j,p in enumerate(ps) if mask>>j&1),(-1)**mask.bit_count()) for mask in range(2**len(ps))]
        count=0
        for choice in product(*(lifted(p,e) for p,e in f)):
            r=sum(x*b for x,b in zip(choice,cr))%M;branches+=1
            for g,sign in terms:
                m=M//g;B=bound//g
                count+=sign*(floor_sum(B,m,1-r,-r)-floor_sum(B,m,-r,-r))
        assert count==cn[d],(d,count,cn[d])
    direct=raw_small(700,70);assert direct==[row for row in rows if row[2]<=700*row[3] and row[3]<=70]
    assert (164634913,44,117,5) in rows and (64*164634913,88,234,5) in rows
    out=dict(sha256=sha256(path.read_bytes()).hexdigest(),denominators=ns,lattices=branches,rows=len(rows),scaled_numerators=sum(gcd(u,v)>1 for n,u,v,d in rows),direct=dict(H=700,D=70,count=len(direct)),gaussian_control=gaussian_control())
    (HERE/'audit.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
    print(out)
if __name__=='__main__':main()
