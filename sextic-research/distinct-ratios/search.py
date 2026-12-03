"""Reverse search by prescribing the three exceptional summands as RHS fractions."""
from argparse import ArgumentParser
from collections import Counter
from itertools import product
from math import gcd,lcm,isqrt
from pathlib import Path
import json
from sympy import divisors, factorint, primerange

def ratios(p,height):
    m=p**6;step=42//p
    roots={}
    for a in range(step,height,step):
        if a%p:roots.setdefault(pow(a,6,m),[]).append(a)
    return [(a,b) for b in range(1,height+1) if gcd(b,42)==1
            for a in roots.get(pow(b,6,m),[]) if a<b and gcd(a,b)==1]

def masks(moduli):
    tables=[]
    for m in moduli:
        s={pow(i,6,m) for i in range(m)}
        good={(x+y)%m for x in s for y in s}
        tables.append((m,good))
    return sorted(tables,key=lambda t:len(t[1])/t[0])

def passes(r,tables):
    return all(r%m in good for m,good in tables)

def sixth_pair(r,fac):
    # s=x²+y² divides r=x⁶+y⁶. Then 3(x²-y²)²=4*r/s-s².
    answer=[]
    ds=[1]
    for p,v in fac.items():
        ds=[d*p**i for d in ds for i in range(v+1)]
    for s in ds:
        if s**3<r or s**3>4*r:continue
        n,rem=divmod(4*(r//s)-s*s,3)
        if rem:continue
        delta=isqrt(n)
        if delta*delta!=n or (s-delta)%2:continue
        a,b=(s-delta)//2,(s+delta)//2
        if a<=0:continue
        x,y=isqrt(a),isqrt(b)
        if x*x==a and y*y==b:
            assert x**6+y**6==r
            answer.append((x,y))
    return answer

def check():
    for p in (2,3,7):
        assert set(ratios(p,195))=={(a,b) for b in range(1,196) for a in range(1,b)
                if gcd(a,b)==1 and gcd(b,42)==1 and gcd(a,42)==42//p and (a**6-b**6)%p**6==0}
    for x in range(1,12):
        for y in range(x,15):
            r=x**6+y**6
            assert (x,y) in sixth_pair(r,factorint(r))

def main():
    ap=ArgumentParser();ap.add_argument('--heights',nargs=3,type=int,default=[250,800,15000])
    ap.add_argument('--out',type=Path,required=True);args=ap.parse_args()
    check()
    sets=[ratios(p,h) for p,h in zip((2,3,7),args.heights)]
    # For any rational representation of an integer, denominators can be chosen
    # coprime to 2 and every prime 3 mod 4 (anisotropy of two squares).
    primes=list(primerange(3,400))
    universal=masks([64,256,729,343,49,81]+[p for p in primes if p%4==3])
    for_t1=masks([p for p in primes if p%4==1]+[125,169,289])
    small=list(primerange(2,3000));bad=[p for p in small if p%4==3]
    pow42=42**6; stats=Counter()
    todo=[]; all_scales=[]
    for triple in product(*sets):
        stats['tries']+=1
        D=lcm(*(b for a,b in triple))
        A=[a*(D//b) for a,b in triple]
        residual=D**6-sum(z**6 for z in A)
        if residual<=0:continue
        r,rem=divmod(residual,pow42)
        assert rem==0 and r>0
        stats['positive']+=1
        if not passes(r,universal):continue
        stats['universal_residues']+=1
        impossible=False
        for p in bad:
            if r%p:continue
            n=r;v=0
            while n%p==0:n//=p;v+=1
            if v%6:impossible=True;break
        if impossible:continue
        stats['universal_small_valuations']+=1
        all_scales.append({'D':D,'A':A,'r':r})
        if not passes(r,for_t1):continue
        stats['integral_residues']+=1
        todo.append({'D':D,'A':A,'r':r})
    result={'heights':args.heights,'list_lengths':list(map(len,sets)),'counts':dict(stats),'candidates':todo,'all_scales':all_scales}
    args.out.write_text(json.dumps(result))
    print({k:v for k,v in result.items() if k not in ('candidates','all_scales')})
if __name__=='__main__':main()
