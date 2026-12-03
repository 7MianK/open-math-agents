"""Independent enumeration count with Euclidean floor sums."""
from itertools import product
from math import prod,gcd
from pathlib import Path
import json,sys
from sympy import isprime
root=Path(__file__).resolve().parent
mods=(128,729,117649);M=prod(mods)
rr={sum(r*(M//m)*pow(M//m,-1,m) for r,m in zip(rs,mods))%M for rs in product(*[[i for i in range(1,m) if pow(i,6,m)==1] for m in mods])}
assert len(rr)==144
def floors(n,m,a,b=0):
    out=0
    while True:
        q,a=divmod(a,m);out+=n*(n-1)//2*q
        q,b=divmod(b,m);out+=n*q
        y=a*n+b
        if y<m:return out
        n,b=divmod(y,m);m,a=a,m
def count(h):
    assert 0<=h<M
    ds=[(1,1),(2,-1),(3,-1),(7,-1),(6,1),(14,1),(21,1),(42,-1)]
    return sum(s*(floors(h//d+1,M,r*d)-floors(h//d+1,M,(r-1)*d)) for r in rr for d,s in ds)
for name in sys.argv[1:]:
    info=(root/f'count-{name}.txt').read_text().split()
    lo,hi,original=map(int,[info[0],info[1],info[3]])
    assert count(hi)-count(lo-1)==original
    seen=set();pr=set()
    for l in (root/f'certificates-{name}.jsonl').open():
        row=json.loads(l);f,e,n=row['f'],row['e'],row['n'];fac=row['factors']
        assert lo<=f<=hi and 0<e<f and gcd(f,e)==1 and gcd(f,42)==1
        assert f**6-e**6==M*n and prod(p**v for p,v in fac)==n
        seen.add((f,e));pr.update(p for p,v in fac)
        if 'inert' in row:
            p=row['inert'];v=dict(fac)[p]%6;assert (p%4==3 and v) or (p==2 and v>1)
    assert len(seen)==int(info[-1]) and all(isprime(p) for p in pr)
    print(name,'floor-sum total',original,'unique screened targets',len(seen),'factor support primes',len(pr))
