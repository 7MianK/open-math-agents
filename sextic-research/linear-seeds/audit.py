"""Independent standard-library verification of the all-scale first-shell exclusion."""
from collections import Counter
from functools import cache
from itertools import product
from math import gcd,isqrt,prod
from pathlib import Path
import json

ROOT=Path(__file__).parent
GAP=7**6
P=[n for n in range(2,401) if all(n%d for d in range(2,isqrt(n)+1))]
scan=json.loads((ROOT/'first-shell.json').read_text())
cert=json.loads((ROOT/'certificates.json').read_text())

@cache
def prime(n):
    if n==2:return True
    a,fac=cert['pratt'][str(n)]
    factorization={int(p):e for p,e in fac.items()}
    return (prod(p**e for p,e in factorization.items())==n-1
            and all(e>0 and 1<p<n and prime(p) for p,e in factorization.items())
            and pow(a,n-1,n)==1 and all(gcd(pow(a,(n-1)//p,n)-1,n)==1 for p in factorization))

def val(n,p):
    j=0
    while not n%p:n//=p;j+=1
    return j,n

@cache
def reduced(p):
    m={2:64,3:9}.get(p,p)
    units={pow(x,6,m) for x in range(m) if x%p}
    others={pow(x,6,m) for x in range(m)}
    return m,{(a+b)%m for a in units for b in others}

def local(n,p):
    j,u=val(n,p)
    m,possible=reduced(p)
    return (u*p**(j%6))%m in possible

def independent_shell():
    # Choose the uniquely 3-divisible member of the pair summing to 7^6 first.
    # Then 6*j + a = 0 modulo 243 determines j modulo 81.
    counts=Counter()
    last={}
    for a in range(21,GAP,21):
        b=GAP-a
        j=(-a//3*41)%81
        for c in range(6*(j or 81),GAP,486):
            if not c%7:continue
            counts['congruence_generated']+=1
            f=GAP+c
            n,r=divmod(f**6-a**6-b**6-c**6,42**6)
            if r:continue
            counts['divisible_by_42_sixth']+=1
            if not all(local(n,q) for q in (2,3,7)):continue
            counts['passes_2_3_7']+=1
            if not all(local(n,q) for q in P if q>7 and q%4==3):continue
            counts['passes_primes_up_to_400']+=1
            last[a,b,c,f]=n
    assert counts==scan['counts']
    for row in scan['bad_prime_obstructions']:
        a,b,c=row['bases'];n=last.pop((a,b,c,row['rhs']))
        p=row['prime'];v=row['valuation']
        assert prime(p) and p%4==3 and v%6 and val(n,p)[0]==v
    for row in scan['locally_soluble']:
        a,b,c=row['bases'];n=last.pop((a,b,c,row['rhs']))
        factors={int(p):e for p,e in row['factorization'].items()}
        assert prod(p**e for p,e in factors.items())==n==row['normalized_residual']
        assert all(prime(p) and e>0 for p,e in factors.items())
        assert any(e%6 for e in factors.values())
        assert all(e%6==0 for p,e in factors.items() if p>400 and p%4==3)
    assert not last
    return counts

def multiply(z,w):
    x,y=z;h,k=w
    return x*h-y*k,x*k+y*h

def gaussian_power(pair,k):
    r=(1,0)
    for _ in range(k):r=multiply(r,pair)
    return r

@cache
def cubes(m):
    return {pow(i,3,m) for i in range(m)}

@cache
def directions(p,m):
    dirs=[(1,t) for t in range(m)]+[(t,1) for t in range(0,m,p)]
    return set((x%m,y%m) for x,y in (gaussian_power(d,6) for d in dirs))

def mod_block(a,b,p,m):
    assert p in P and val(m,p)[1]==1
    for h,k in directions(p,m):
        x=(a*h-b*k)%m;y=(a*k+b*h)%m
        if (x%p or y%p) and x in cubes(m) and y in cubes(m):
            return False
    return True

def split_block(b,c,p,m):
    assert p in P and val(m,p)[1]==1
    sixth={pow(x,6,m) for x in range(m)}
    left={b*z%m for z in sixth};right={c*z%m for z in sixth}
    for u,v in product(range(m),repeat=2):
        if not(u%p or v%p):continue
        t,s=u*u,v*v
        if (t+s)%m in left and (t*t-t*s+s*s)%m in right:
            return False
    return True


EXCEPTIONS={172195:(2,64),194287:(19,19),217597:(43,43)}

def all_scales():
    gaussian_count=0
    other=[]
    for row in scan['locally_soluble']:
        n=row['normalized_residual']
        factors={int(p):e for p,e in row['factorization'].items()}
        orientations={(1,0)}
        for p,e in factors.items():
            if not e%6:continue
            u,v=cert['splits'][str(p)]
            assert u*u+v*v==p
            a,b=gaussian_power((u,v),e%6)
            orientations={multiply(z,(a,b*s)) for z in orientations for s in [-1,1]}
        open_coeff=False
        for a,b,kind,*detail in cert['gaussian'][str(n)]:
            orientations.remove((a,b))
            if kind=='m':
                p,m=detail
                assert mod_block(a,b,p,m)
            elif kind=='r':
                p,i=detail
                assert p in factors and factors[p]%6 and p%12==1 and (i*i+1)%p==0
                vals=[(a+b*i)%p,(a-b*i)%p]
                assert vals.count(0)==1 and pow(max(vals)*pow(2,-1,p)%p,(p-1)//3,p)!=1
            else:
                assert kind=='open'
                open_coeff=True
        assert not orientations
        if not open_coeff:
            gaussian_count+=1
            continue
        p,m=EXCEPTIONS[row['rhs']]
        opts=[(1,1)]
        for t,e in factors.items():
            k=t**(e%6)
            if k==1:continue
            opts=[(a*k,b) for a,b in opts]+([(a,b*k) for a,b in opts] if t%12==1 else [])
        for b,c in opts:
            if isqrt(c)**2==c:
                # E:y²=x³−x²+x has only positive abscissa 1, proven in README.
                assert any((e-(q==2))%6 for q,e in factors.items()) or 2 not in factors
            else:assert split_block(b,c,p,m)
        other.append(row['rhs'])
    return gaussian_count,sorted(other)

if __name__=='__main__':
    tallies=independent_shell()
    count,other=all_scales()
    assert set(other)==set(EXCEPTIONS)
    print(json.dumps(dict(independent_counts=tallies,pratt_primes=len(cert['pratt'])+1,
                          gaussian_exclusions=count,cyclotomic_exclusions=other),indent=2))
